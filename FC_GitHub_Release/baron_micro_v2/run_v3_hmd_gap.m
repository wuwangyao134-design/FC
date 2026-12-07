function out = run_v3_hmd_gap()
% HMD on the 3x3 one-to-one micro-instance, compared with the certified
% per-weight exact front in v3_exact.mat.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));

problem = make_micro_problem3([0.7e6 0.7e6 1.0e6], [4e9 4.5e9 5e9], 0.27);
E = load(fullfile(v2dir,'v3_exact.mat'));
exactFront = unique(round(E.out.Front, 6), 'rows', 'stable');
ideal = min(exactFront,[],1);
nadir = max(exactFront,[],1);
range = max(nadir-ideal,1e-9);

params = struct('N',100,'T_max',75,'pc',0.9,'pm',0.05,'mu',20,'mum',20, ...
    'pm_cont_coeff',0.8,'pm_disc_coeff',1.2,'mum_cont_coeff',1.1,'mum_disc_coeff',0.9, ...
    'adaptive_enabled',true,'hybrid_enabled',true,'memory_ratio',0, ...
    'pm_min',0.01,'pm_max',0.1,'mum_min',5,'mum_max',20,'eq8_enabled',true);

seeds = 1:30; n = numel(seeds);
igd = nan(n,1); gap = nan(n,5); selE = nan(n,1); selD = nan(n,1);
feasCount = nan(n,1); rt = nan(n,1);
weights = [0 0.25 0.5 0.75 1];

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

    Fn = (F - ideal)./range;
    En = (exactFront - ideal)./range;
    d = 0;
    for i = 1:size(En,1)
        d = d + min(sqrt(sum((Fn-En(i,:)).^2,2)));
    end
    igd(k) = d/size(En,1);

    for w = 1:numel(weights)
        ww = weights(w);
        sH = ww*Fn(:,1) + (1-ww)*Fn(:,2);
        sE = ww*En(:,1) + (1-ww)*En(:,2);
        gap(k,w) = max(0, min(sH)-min(sE));
    end

    ok = tm(feas) <= problem.Tslot;
    if any(ok)
        rawF = raw(feas,:);
        okIdx = find(ok);
        [selE(k), j] = min(rawF(okIdx,2));
        selD(k) = rawF(okIdx(j),1);
    end
end

fprintf('\n===== HMD on 3x3 micro, %d seeds, %d gens =====\n', n, params.T_max);
fprintf('exact front:\n'); disp(exactFront);
fprintf('IGD (normalized): %.6f +/- %.6f\n', mean(igd,'omitnan'), std(igd,'omitnan'));
for w = 1:numel(weights)
    fprintf('weighted gap w=%.2f: %.6f +/- %.6f\n', weights(w), ...
        mean(gap(:,w),'omitnan'), std(gap(:,w),'omitnan'));
end
fprintf('selected E: %.6f +/- %.6f J (exact %.6f)\n', ...
    mean(selE,'omitnan'), std(selE,'omitnan'), min(exactFront(:,2)));
fprintf('feasible points: %.1f +/- %.1f, runtime: %.3f +/- %.3f s\n', ...
    mean(feasCount,'omitnan'), std(feasCount,'omitnan'), ...
    mean(rt,'omitnan'), std(rt,'omitnan'));

out.IGD = igd; out.Gap = gap; out.SelectedE = selE; out.SelectedD = selD;
out.Feasible = feasCount; out.Runtime = rt; out.ExactFront = exactFront;
save(fullfile(v2dir,'v3_hmd_gap.mat'),'out','weights');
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
