function out = run_v2_hmd_gap()
% Run HMD-NSGA-II on the v2 micro-instance and compare with the certified
% exact front from run_v2_formal.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));

problem = make_micro_problem([5e6 8e6], 10e6, 2.5);
problem.fogNodeProperties.cpu_cycle_rate = [4e9 5e9];

E = load(fullfile(v2dir,'v2_exact.mat'));
exactFront = E.out.Front;
% Keep the certified nondominated points; collapse numerical duplicates.
exactFront = unique(round(exactFront, 6), 'rows', 'stable');
ideal = min(exactFront, [], 1);
nadir = max(exactFront, [], 1);
range = max(nadir - ideal, 1e-9);

params = struct('N',100,'T_max',75,'pc',0.9,'pm',0.05,'mu',20,'mum',20, ...
    'pm_cont_coeff',0.8,'pm_disc_coeff',1.2,'mum_cont_coeff',1.1,'mum_disc_coeff',0.9, ...
    'adaptive_enabled',true,'hybrid_enabled',true,'memory_ratio',0, ...
    'pm_min',0.01,'pm_max',0.1,'mum_min',5,'mum_max',20,'eq8_enabled',true);

seeds = 1:30;
n = numel(seeds);
igd = nan(n,1); gap = nan(n,5); selE = nan(n,1); selD = nan(n,1);
feasCount = nan(n,1); rt = nan(n,1);
weights = [0 0.25 0.5 0.75 1];  % delay weight

for k = 1:n
    rng(seeds(k));
    tic;
    evalc('Pop = HMD_NSGA_II(problem, params, []);');
    rt(k) = toc;
    A = FindAllFronts(Pop); A = A{1};
    if isempty(A), continue; end
    ev = EvaluateParticle(A, problem);
    raw = ev.RawObjectives;
    tm = reshape(ev.Tmax,[],1);
    feas = ev.IsFeasible & all(isfinite(raw),2);
    feasCount(k) = nnz(feas);
    if ~any(feas), continue; end
    F = ndFilter(raw(feas,:));
    if isempty(F), continue; end

    % Normalized IGD: exact points to HMD front
    Fn = (F - ideal) ./ range;
    En = (exactFront - ideal) ./ range;
    d = 0;
    for i = 1:size(En,1)
        d = d + min(sqrt(sum((Fn - En(i,:)).^2, 2)));
    end
    igd(k) = d / size(En,1);

    % Weighted additive gaps
    for w = 1:numel(weights)
        ww = weights(w);
        sH = ww*Fn(:,1) + (1-ww)*Fn(:,2);
        sE = ww*En(:,1) + (1-ww)*En(:,2);
        gap(k,w) = max(0, min(sH) - min(sE));
    end

    % Deployed deadline-min-energy point
    ok = tm(feas) <= problem.Tslot;
    if any(ok)
        rawF = raw(feas,:);
        okIdx = find(ok);
        [selE(k), j] = min(rawF(okIdx,2));
        selD(k) = rawF(okIdx(j),1);
    end
end

fprintf('\n===== HMD on v2 micro-instance, %d seeds, %d gens =====\n', n, params.T_max);
fprintf('exact front: '); disp(exactFront);
fprintf('IGD (normalized): %.4f +/- %.4f\n', mean(igd,'omitnan'), std(igd,'omitnan'));
for w = 1:numel(weights)
    fprintf('weighted gap w=%.2f: %.4f +/- %.4f\n', weights(w), ...
        mean(gap(:,w),'omitnan'), std(gap(:,w),'omitnan'));
end
fprintf('selected E (deadline-min): %.4f +/- %.4f J (exact %.4f)\n', ...
    mean(selE,'omitnan'), std(selE,'omitnan'), min(exactFront(:,2)));
fprintf('feasible points: %.1f +/- %.1f, runtime: %.3f +/- %.3f s\n', ...
    mean(feasCount,'omitnan'), std(feasCount,'omitnan'), ...
    mean(rt,'omitnan'), std(rt,'omitnan'));

out.IGD = igd; out.Gap = gap; out.SelectedE = selE;
out.SelectedD = selD; out.Feasible = feasCount; out.Runtime = rt;
save(fullfile(v2dir,'v2_hmd_gap.mat'),'out','exactFront','weights');
end

function Q = ndFilter(P)
keep = true(size(P,1),1);
for i = 1:size(P,1)
    if ~keep(i), continue; end
    dom = all(P <= P(i,:),2) & any(P < P(i,:),2);
    if any(dom), keep(i) = false; end
end
Q = P(keep,:); Q = sortrows(Q,1);
end
