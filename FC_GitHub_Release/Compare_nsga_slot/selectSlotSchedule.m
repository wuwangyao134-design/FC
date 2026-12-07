function [choice, frontMean] = selectSlotSchedule(archive, slotSeconds, controlSeconds, startTimer, lambda)
% The timer starts at release, before invoking the solver. Control time is
% a scenario assumption. Simulated execution starts after dispatch.
%
% lambda (optional, default 0) selects among deadline-feasible candidates:
%   lambda = 0 : minimum energy, then earliest completion (original rule)
%   lambda > 0 : minimize lambda*normalized(delay) + (1-lambda)*normalized(energy)
%                computed over the deadline-feasible candidates of this slot.
% The delay axis is Objectives(:,1) (mean completion delay under the default
% mean-delay model). The hard deadline always uses each candidate's Tmax.
    validateattributes(controlSeconds, {'double'}, {'vector','real','finite','nonnegative'});
    if nargin < 5 || isempty(lambda)
        lambda = 0;
    end
    validateattributes(lambda, {'double'}, {'scalar','real','finite','>=',0,'<=',1});

    [frontMean, indices] = meanFeasibleFrontTmax(archive);
    entry = struct('Position', [], 'Energy', NaN, 'ExecutionTmax', NaN, ...
        'DecisionSeconds', NaN, 'BatchSeconds', NaN, 'DeadlineMet', false, ...
        'ControlSeconds', NaN, 'RadioEnergy', NaN, 'FogEnergy', NaN, ...
        'MeanDelay', NaN, 'WeightedScore', NaN);
    choice = repmat(entry,size(controlSeconds));
    order = [];

    if ~isempty(indices)
        objectives = vertcat(archive(indices).Objectives);
        makespans = reshape([archive(indices).Tmax], [], 1);
        % In energy ties prefer the earlier completion.
        [~, order] = sortrows([objectives(:,2), makespans], [1 2]);
    end
    commonSeconds = toc(startTimer);
    for b = 1:numel(controlSeconds)
        branch = tic;
        choice(b).ControlSeconds = controlSeconds(b);
        if lambda == 0
            % Original rule: first (lowest-energy) candidate that meets the deadline.
            for k = order'
                schedule = archive(indices(k)).Position;
                elapsed = commonSeconds + toc(branch);
                finish = elapsed + controlSeconds(b) + makespans(k);
                if finish <= slotSeconds
                    choice(b).Position = schedule;
                    choice(b).Energy = objectives(k,2);
                    choice(b).ExecutionTmax = makespans(k);
                    choice(b).DecisionSeconds = elapsed;
                    choice(b).BatchSeconds = finish;
                    choice(b).DeadlineMet = true;
                    choice(b).MeanDelay = objectives(k,1);
                    break
                end
            end
        else
            % Preference-aware rule: normalize delay and energy over the
            % candidates that satisfy this branch's remaining budget.
            elapsed = commonSeconds + toc(branch);
            feasible = find(elapsed + controlSeconds(b) + makespans <= slotSeconds);
            if ~isempty(feasible)
                delay = objectives(feasible,1);
                energy = objectives(feasible,2);
                delayScale = max(max(delay) - min(delay), eps);
                energyScale = max(max(energy) - min(energy), eps);
                delay_norm = (delay - min(delay)) / delayScale;
                energy_norm = (energy - min(energy)) / energyScale;
                score = lambda*delay_norm + (1-lambda)*energy_norm;
                [~, perm] = sortrows([score, energy, makespans(feasible)], [1 2 3]);
                sel = feasible(perm(1));
                choice(b).Position = archive(indices(sel)).Position;
                choice(b).Energy = objectives(sel,2);
                choice(b).ExecutionTmax = makespans(sel);
                choice(b).DecisionSeconds = elapsed;
                choice(b).BatchSeconds = elapsed + controlSeconds(b) + makespans(sel);
                choice(b).DeadlineMet = true;
                choice(b).MeanDelay = objectives(sel,1);
                choice(b).WeightedScore = score(perm(1));
            end
        end
        if ~choice(b).DeadlineMet
            choice(b).DecisionSeconds = commonSeconds + toc(branch);
        end
    end
end
