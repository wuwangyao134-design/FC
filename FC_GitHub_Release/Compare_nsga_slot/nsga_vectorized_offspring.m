function Offspring = nsga_vectorized_offspring(P1, P2, problem, params, gen, template, opts)
% Vectorized NSGA-II-style offspring generation.
% Preserves the operator semantics of the calling algorithm:
%   opts.discrete : 'single_point' (HMD) | 'uniform' (DNSGA/MOEAD/NSGA-III)
%   opts.mutation : 'adaptive' (HMD) | 'fixed' (DNSGA/MOEAD/NSGA-III)
%   opts.hybrid   : continuous SBX + discrete crossover, or SBX for all vars
%   opts.single_child : true for MOEA/D (one child per parent pair)
%   opts.outer_gate   : true for DNSGA/MOEAD, which gate Crossover before
%                       calling the internal pc gates
%   opts.mum_scale    : fixed-mutation mum multiplier (HMD fixed mode = mum_cont_coeff)
    if nargin < 7, opts = struct(); end
    if ~isfield(opts,'discrete'), opts.discrete = 'uniform'; end
    if ~isfield(opts,'mutation'), opts.mutation = 'fixed'; end
    if ~isfield(opts,'hybrid'), opts.hybrid = true; end
    if ~isfield(opts,'single_child'), opts.single_child = false; end
    if ~isfield(opts,'outer_gate'), opts.outer_gate = false; end
    if ~isfield(opts,'mum_scale'), opts.mum_scale = 1; end

    nT = problem.nTerminals;
    nF = problem.nFogNodes;
    if opts.single_child
        N = numel(P1);
        nPair = N;
    else
        nPair = numel(P1);
        N = 2 * nPair;
    end

    bw1 = cell2mat(arrayfun(@(s) s.Position.bandwidth, P1, 'UniformOutput', false));
    bw2 = cell2mat(arrayfun(@(s) s.Position.bandwidth, P2, 'UniformOutput', false));
    off1 = cell2mat(arrayfun(@(s) s.Position.offloading, P1, 'UniformOutput', false));
    off2 = cell2mat(arrayfun(@(s) s.Position.offloading, P2, 'UniformOutput', false));
    if problem.searchDeployment
        dep1 = cell2mat(arrayfun(@(s) s.Position.deployment, P1, 'UniformOutput', false));
        dep2 = cell2mat(arrayfun(@(s) s.Position.deployment, P2, 'UniformOutput', false));
    end
    if strcmp(opts.mutation, 'adaptive')
        cd1 = reshape([P1.CrowdingDistance], [], 1);
        cd2 = reshape([P2.CrowdingDistance], [], 1);
    end

    if opts.outer_gate
        outer = rand(nPair,1) <= params.pc;
    else
        outer = true(nPair,1);
    end
    doC = outer & (rand(nPair,1) <= params.pc);
    doD = outer & (rand(nPair,1) <= params.pc);

    [bw1c, bw2c] = sbx_mat(bw1, bw2, params.mu, doC);
    if problem.searchDeployment
        [dep1c, dep2c] = sbx_mat(dep1, dep2, params.mu, doC);
    end

    if opts.hybrid
        if strcmp(opts.discrete, 'single_point')
            cp = randi(max(1, nT - 1), nPair, 1);
            mask = bsxfun(@gt, 1:nT, cp);
            mask(~doD, :) = false;
            off1c = off1; off2c = off2;
            off1c(mask) = off2(mask);
            off2c(mask) = off1(mask);
        else
            mask = (rand(nPair, nT) < 0.5) & doD;
            off1c = off1; off2c = off2;
            off1c(mask) = off2(mask);
            off2c(mask) = off1(mask);
        end
    else
        [off1c, off2c] = sbx_mat(off1, off2, params.mu, doC);
    end

    if opts.single_child
        bw = bw1c; off = off1c;
        if problem.searchDeployment
            dep = dep1c;
        else
            dep = repmat(problem.fixedDeployment, N, 1);
        end
        if strcmp(opts.mutation, 'adaptive'), cd = cd1; else, cd = ones(N,1); end
    else
        bw = zeros(N, nT); bw(1:2:end,:) = bw1c; bw(2:2:end,:) = bw2c;
        off = zeros(N, nT); off(1:2:end,:) = off1c; off(2:2:end,:) = off2c;
        if problem.searchDeployment
            dep = zeros(N, size(dep1c,2));
            dep(1:2:end,:) = dep1c; dep(2:2:end,:) = dep2c;
        else
            dep = repmat(problem.fixedDeployment, N, 1);
        end
        if strcmp(opts.mutation, 'adaptive')
            cd = zeros(N,1); cd(1:2:end) = cd1; cd(2:2:end) = cd2;
        else
            cd = ones(N,1);
        end
    end

    if strcmp(opts.mutation, 'adaptive')
        xi_g = 1 - (gen / params.T_max)^2;
        phi = min(1, max(0.01, cd));
        phi(isinf(cd)) = 0.5;
        base_pm = params.pm_min + (params.pm_max - params.pm_min) * xi_g .* phi;
        base_mum = params.mum_max - (params.mum_max - params.mum_min) * xi_g .* phi;
        pm_cont = base_pm * params.pm_cont_coeff;
        pm_disc = base_pm * params.pm_disc_coeff;
        mum = base_mum * params.mum_cont_coeff;
    else
        pm_cont = params.pm * get_coeff(params, 'pm_cont_coeff');
        pm_disc = params.pm * get_coeff(params, 'pm_disc_coeff');
        mum = params.mum * opts.mum_scale;
    end

    gate = rand(N,1) <= pm_cont;
    bw = mutate_cont_mat(bw, gate, mum, problem.bounds.bandwidth(1,:), problem.bounds.bandwidth(2,:));
    if problem.searchDeployment
        dep = mutate_cont_mat(dep, gate, mum, problem.bounds.deployment(1,:), problem.bounds.deployment(2,:));
    end

    if nF > 1
        mask_off = rand(N, nT) < pm_disc;
        r = randi(nF - 1, N, nT);
        new_off = r + (r >= off);
        off(mask_off) = new_off(mask_off);
    end

    bw = max(min(bw, problem.bounds.bandwidth(2,:)), problem.bounds.bandwidth(1,:));
    if problem.searchDeployment
        dep = max(min(dep, problem.bounds.deployment(2,:)), problem.bounds.deployment(1,:));
    end
    off = max(1, min(nF, round(off)));

    Offspring = repmat(template, N, 1);
    for i = 1:N
        Offspring(i).Position.deployment = dep(i,:);
        Offspring(i).Position.bandwidth = bw(i,:);
        Offspring(i).Position.offloading = off(i,:);
    end
end

function c = get_coeff(params, name)
    if isfield(params, name), c = params.(name); else, c = 1; end
end

function [c1, c2] = sbx_mat(p1, p2, mu, doC)
    u = rand(size(p1));
    beta = zeros(size(p1));
    lo = u <= 0.5;
    beta(lo) = (2*u(lo)).^(1/(mu+1));
    beta(~lo) = (1./(2*(1-u(~lo)))).^(1/(mu+1));
    c1 = 0.5 * ((1+beta).*p1 + (1-beta).*p2);
    c2 = 0.5 * ((1-beta).*p1 + (1+beta).*p2);
    c1(~doC,:) = p1(~doC,:);
    c2(~doC,:) = p2(~doC,:);
end

function x = mutate_cont_mat(x, gate, mum, lb, ub)
    [N, D] = size(x);
    u = rand(N, D);
    mum_vec = mum(:);
    if numel(mum_vec) == 1
        mum_mat = repmat(mum_vec, N, D);
    else
        mum_mat = repmat(mum_vec, 1, D);
    end
    delta = zeros(N, D);
    lo = u < 0.5;
    delta(lo) = (2*u(lo)).^(1./(mum_mat(lo)+1)) - 1;
    delta(~lo) = 1 - (2*(1-u(~lo))).^(1./(mum_mat(~lo)+1));
    x(gate,:) = x(gate,:) + delta(gate,:) .* (ub - lb);
    x = max(min(x, ub), lb);
end
