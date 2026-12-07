function [Results, transmissionByTerminal] = EvaluateParticle(input_data, problem)
% Optional uplink energy in joules, indexed by candidate row and terminal column.
%EVALUATEPARTICLE Evaluate latency, energy, and constraint violation.
%   The legacy penalized Objectives field is retained for all existing
%   evolutionary algorithms.  RawObjectives, ConstraintViolation, and
%   IsFeasible are additionally returned for learning algorithms so that
%   constraint information is not hidden behind the 1e9 hard penalty.

    if isstruct(input_data) && isfield(input_data, 'Position')
        pop_positions = input_data;
    elseif isstruct(input_data) && isfield(input_data, 'deployment')
        temp_pop.Position = input_data;
        pop_positions = temp_pop;
    else
        error('EvaluateParticle:UnsupportedInput', ...
              'The input must be a population or a Position structure.');
    end

    n_pop = numel(pop_positions);
    n_term = problem.nTerminals;
    n_fog = problem.nFogNodes;

    term_pos = problem.terminalProperties.positions;
    task_sizes = problem.terminalProperties.task_sizes;
    pt_dbm = problem.terminalProperties.Pt_dbm;
    fc = problem.terminalProperties.fc;
    cpu_rates = problem.fogNodeProperties.cpu_cycle_rate;
    t_slot = problem.Tslot;
    effectiveBandwidth = zeros(n_pop, n_term);
    hasFactoryChannel = isfield(problem,'factoryChannel');
    fixedDeployment = isfield(problem,'fixedDeployment');
    useLinkTable = hasFactoryChannel && fixedDeployment && isfield(problem,'fixedFactoryLinks');
    if useLinkTable
        links = problem.fixedFactoryLinks;
        useLinkTable = isequal(links.fogXY,reshape(problem.fixedDeployment,2,[])') && ...
            isequal(links.terminalXY,term_pos) && isequal(links.channel,problem.factoryChannel);
        outside = links.fogXY < problem.area(:,1)' | links.fogXY > problem.area(:,2)';
        outsideCount = nnz(outside);
        terminalIndices = 1:n_term;
    end

    pt_watt = 10.^(pt_dbm / 10) / 1e3;
    useKappaEnergy = false;
    if isfield(problem,'radio')
        ulShare = problem.radio.uplinkShare;
        assert(isscalar(ulShare) && ulShare > 0 && ulShare <= 1);
        constant_comp = problem.radio.fnJoulesPerBit .* task_sizes;
        if isfield(problem.radio,'energyModel') && ...
                strcmpi(problem.radio.energyModel,'kappa') && ...
                isfield(problem.radio,'kappa')
            useKappaEnergy = true;
            kappa_eff = problem.radio.kappa;
        end
    else
        ulShare = 1;
        constant_comp = 0.1e-6 .* task_sizes;
    end

    if isfield(problem,'cyclesPerBit') && ~isempty(problem.cyclesPerBit)
        cycles_per_bit = problem.cyclesPerBit;
    else
        cycles_per_bit = 1000;
    end
    task_cycles = task_sizes * cycles_per_bit;

    all_objectives = zeros(n_pop, 2);
    all_raw_objectives = zeros(n_pop, 2);
    all_tmax = zeros(n_pop, 1);
    all_violation = zeros(n_pop, 1);
    all_feasible = false(n_pop, 1);
    all_transmission_energy = zeros(n_pop, 1);
    all_computation_energy = zeros(n_pop, 1);
    if nargout > 1
        transmissionByTerminal = zeros(n_pop,n_term);
    end

    for p = 1:n_pop
        current = pop_positions(p).Position;
        if fixedDeployment && ~isequal(current.deployment,problem.fixedDeployment)
            error('Deployment:ChangedDuringOperation','Candidate changed the preplanned FN coordinates.');
        end
        bandwidth = repairScheduleBandwidth(current.bandwidth, ...
            problem.bounds.bandwidth, problem.systemTotalBandwidth);
        effectiveBandwidth(p, :) = bandwidth;
        offloading = round(current.offloading);

        if numel(offloading) ~= n_term || any(offloading < 1 | offloading > n_fog)
            error('EvaluateParticle:InvalidOffloading', ...
                  'Every offloading index must be an integer in [1,nFogNodes].');
        end

        link_violation = 0;
        propagation_time = 0;
        if useLinkTable
            indices = terminalIndices + (offloading(:)' - 1) * n_term;
            path_loss = reshape(links.loss(indices),1,[]);
            propagation_time = reshape(links.propagation(indices),1,[]);
            link_violation = nnz(~links.inRange(indices)) + outsideCount;
        elseif hasFactoryChannel
            fog_pos = reshape(current.deployment, [2, n_fog])';
            selected_fog = fog_pos(offloading, :);
            [path_loss,distance,in_range] = factoryLinkLoss( ...
                problem.factoryChannel,term_pos,selected_fog);
            outside = fog_pos < problem.area(:,1)' | fog_pos > problem.area(:,2)';
            link_violation = nnz(~in_range) + nnz(outside);
            propagation_time = distance / 299792458;
        else
            % Historical inputs and legacy analytical micro-instances.
            fog_pos = reshape(current.deployment, [2, n_fog])';
            selected_fog = fog_pos(offloading, :);
            distance = sqrt(sum((term_pos - selected_fog).^2, 2))';
            distance = max(distance, 1);

            p_los = (distance < 5) + ...
                    (distance >= 5) .* exp(-(distance - 5) / 65);
            pl_los = 16.9*log10(distance) + 32.8 + ...
                     20*log10(fc/1e9) + problem.fixed_shadow_LoS_val;
            pl_nlos = 38.3*log10(distance) + 17.3 + ...
                      24.9*log10(fc/1e9) + problem.fixed_shadow_NLoS_val;
            path_loss = p_los .* pl_los + (1-p_los) .* pl_nlos;

        end

        noise_dbm = -174 + 10*log10(bandwidth)+5;
        snr_linear = 10.^((pt_dbm - path_loss - noise_dbm) / 10);
        capacity = bandwidth .* log2(1 + snr_linear);
        airtime = task_sizes ./ capacity;
        transmission_time = airtime ./ ulShare;
        transmission_time(capacity <= 0 | ~isfinite(capacity)) = 1e6;

        arrival_time = transmission_time + propagation_time;
        finish_time = zeros(1, n_term);
        node_tmax = 0;
        cpu_violation = 0;

        for node = 1:n_fog
            assigned = (offloading == node);
            if ~any(assigned)
                continue;
            end

            node_cycles = sum(task_cycles(assigned));
            node_capacity = cpu_rates(node) * t_slot;
            cpu_violation = cpu_violation + ...
                max(0, node_cycles - node_capacity) / max(node_capacity, eps);

            [arrivals, order] = sort(arrival_time(assigned));
            service = task_cycles(assigned) / cpu_rates(node);
            service = service(order);
            completions = zeros(1, numel(arrivals));
            last_finish = 0;
            for j = 1:numel(arrivals)
                last_finish = max(arrivals(j), last_finish) + service(j);
                completions(j) = last_finish;
            end

            local_finish = finish_time(assigned);
            local_finish(order) = completions;
            finish_time(assigned) = local_finish;
            node_tmax = max(node_tmax, last_finish);
        end

        if isfield(problem,'delayObjective') && ...
                strcmpi(problem.delayObjective,'tmax')
            raw_delay = node_tmax;   % deadline-aligned latency objective
        else
            raw_delay = mean(finish_time);
        end
        if isfield(problem,'radio')
            transmission_energy = problem.radio.uplinkWatts .* airtime + ...
                problem.radio.connectedWatts .* (transmission_time-airtime);
        else
            transmission_energy = (pt_watt / 0.2 + 5e-6 .* bandwidth) .* transmission_time;
        end
        if useKappaEnergy
            f_assigned = reshape(cpu_rates(offloading),1,[]);
            computation_energy = kappa_eff .* (f_assigned.^2) .* task_cycles;
        else
            computation_energy = constant_comp;
        end
        raw_energy = sum(transmission_energy + computation_energy);

        time_violation = max(0, node_tmax / t_slot - 1);
        total_violation = time_violation + cpu_violation + link_violation;
        feasible = isfinite(raw_delay) && isfinite(raw_energy) && ...
                   total_violation <= 1e-10;

        penalized = [raw_delay, raw_energy];
        if ~feasible
            penalized = penalized + 1e9;
        end

        all_objectives(p, :) = penalized;
        all_raw_objectives(p, :) = [raw_delay, raw_energy];
        all_tmax(p) = node_tmax;
        all_violation(p) = total_violation;
        all_feasible(p) = feasible;
        all_transmission_energy(p) = sum(transmission_energy);
        all_computation_energy(p) = sum(computation_energy);
        if nargout > 1
            transmissionByTerminal(p,:) = transmission_energy;
        end
    end

    Results.EffectiveBandwidth = effectiveBandwidth;
    Results.Objectives = all_objectives;
    Results.RawObjectives = all_raw_objectives;
    Results.Tmax = all_tmax;
    Results.ConstraintViolation = all_violation;
    Results.IsFeasible = all_feasible;
    Results.TransmissionEnergy = all_transmission_energy;
    Results.ComputationEnergy = all_computation_energy;
end
