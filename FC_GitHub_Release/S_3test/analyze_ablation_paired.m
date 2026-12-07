function analyze_ablation_paired()
% Paired analysis of the formal S5 six-arm ablation (2026-12-03 run).
root = 'E:\guthub-matlab\第二篇论文代码\leachkmeans-master\S_3test';
f = fullfile(root, 'AblationResults_Output', 'S5_20261203_212010', ...
    'Ablation_S5_Results_20261203_212010.mat');
S = load(f);
R = S.all_results;
names = S.alg_names;
nR = S.num_stat_runs;
nS = S.nSlots;
fprintf('completed_runs=%d, runs=%d, slots=%d\n', S.completed_runs, nR, nS);

fprintf('\n=== ARM SUMMARY ===\n');
for a = 1:numel(names)
    nm = names{a};
    igd = R.(nm).IGD; hv = R.(nm).HV; sp = R.(nm).Spacing;
    fprintf('%-16s | t10 IGD %.6f+-%.6f HV %.6f+-%.6f SP %.5f+-%.5f | all-slot IGD %.6f HV %.6f | NaN %d\n', ...
        nm, mean(igd(:,end),'omitnan'), std(igd(:,end),0,'omitnan'), ...
        mean(hv(:,end),'omitnan'), std(hv(:,end),0,'omitnan'), ...
        mean(sp(:,end),'omitnan'), std(sp(:,end),0,'omitnan'), ...
        mean(igd(:),'omitnan'), mean(hv(:),'omitnan'), sum(isnan(igd(:))));
end

full = 'HMD_Full';
fprintf('\n=== PAIRED AT t=10 (Full minus arm; IGD lower better, HV higher better) ===\n');
for a = 1:numel(names)
    nm = names{a};
    if strcmp(nm, full), continue; end
    dI = R.(full).IGD(:,end) - R.(nm).IGD(:,end);
    dH = R.(full).HV(:,end) - R.(nm).HV(:,end);
    dI = dI(~isnan(dI)); dH = dH(~isnan(dH));
    wI = sum(dI<0); lI = sum(dI>0); tI = numel(dI)-wI-lI;
    wH = sum(dH>0); lH = sum(dH<0); tH = numel(dH)-wH-lH;
    pI = NaN; pH = NaN;
    try, pI = signrank(dI); catch, end
    try, pH = signrank(dH); catch, end
    fprintf('%-16s IGD diff %+.6f (Full better %d/%d/%d, p=%.4g) | HV diff %+.6f (Full better %d/%d/%d, p=%.4g)\n', ...
        nm, mean(dI), wI, lI, tI, pI, mean(dH), wH, lH, tH, pH);
end

fprintf('\n=== PER-SLOT IGD mean ===\n');
fprintf('%4s', 'slot'); for a = 1:numel(names), fprintf(' %16s', names{a}); end; fprintf('\n');
for t = 1:nS
    fprintf('%4d', t);
    for a = 1:numel(names)
        fprintf(' %16.6f', mean(R.(names{a}).IGD(:,t),'omitnan'));
    end
    fprintf('\n');
end

fprintf('\n=== PER-SLOT HV mean ===\n');
fprintf('%4s', 'slot'); for a = 1:numel(names), fprintf(' %16s', names{a}); end; fprintf('\n');
for t = 1:nS
    fprintf('%4d', t);
    for a = 1:numel(names)
        fprintf(' %16.6f', mean(R.(names{a}).HV(:,t),'omitnan'));
    end
    fprintf('\n');
end

fprintf('\n=== ALL-SLOT PAIRED: Full vs no_Hybrid ===\n');
dI = R.(full).IGD - R.('HMD_no_Hybrid').IGD;
ok = ~isnan(dI);
fprintf('cell-level IGD diff %+.6f; Full better %d, worse %d of %d\n', ...
    mean(dI(ok)), sum(dI(ok)<0), sum(dI(ok)>0), sum(ok(:)));
mF = mean(R.(full).IGD, 2, 'omitnan');
mN = mean(R.('HMD_no_Hybrid').IGD, 2, 'omitnan');
okr = ~isnan(mF) & ~isnan(mN);
fprintf('run-mean IGD: Full better in %d/%d runs; mean diff %+.6f\n', ...
    sum(mF(okr)<mN(okr)), sum(okr), mean(mF(okr)-mN(okr)));
dH = R.(full).HV - R.('HMD_no_Hybrid').HV;
okH = ~isnan(dH);
fprintf('cell-level HV diff %+.6f; Full better %d, worse %d of %d\n', ...
    mean(dH(okH)), sum(dH(okH)>0), sum(dH(okH)<0), sum(okH(:)));
hF = mean(R.(full).HV, 2, 'omitnan');
hN = mean(R.('HMD_no_Hybrid').HV, 2, 'omitnan');
okrH = ~isnan(hF) & ~isnan(hN);
fprintf('run-mean HV: Full better in %d/%d runs; mean diff %+.6f\n', ...
    sum(hF(okrH)>hN(okrH)), sum(okrH), mean(hF(okrH)-hN(okrH)));

% Also compare every arm to Standard_NSGAII at t=10
fprintf('\n=== PAIRED AT t=10 vs Standard_NSGAII ===\n');
for a = 1:numel(names)
    nm = names{a};
    if strcmp(nm, 'Standard_NSGAII'), continue; end
    dI = R.(nm).IGD(:,end) - R.('Standard_NSGAII').IGD(:,end);
    dH = R.(nm).HV(:,end) - R.('Standard_NSGAII').HV(:,end);
    dI = dI(~isnan(dI)); dH = dH(~isnan(dH));
    fprintf('%-16s IGD diff %+.6f (better %d/%d) | HV diff %+.6f (better %d/%d)\n', ...
        nm, mean(dI), sum(dI<0), numel(dI), mean(dH), sum(dH>0), numel(dH));
end
end
