function s8_report_table()
% Exact S8 reporting numbers at Tslot = 5 s (nominal control 0.10 s).
repoRoot = fileparts(fileparts(mfilename('fullpath')));
base = fullfile(repoRoot, 'Compare_nsga_slot', 'R2_Calibrated_Results', '20261203_002104');
f = dir(fullfile(base,'Experiment_Statistical_Results_*.mat'));
S = load(fullfile(base,f(1).name));
algs = {'MyNSGA_II','NSGA_II','MOEA_D','INSGA_II','NSGA_III','DRL_Baseline'};
% nominal control index = 0.10 s (control_seconds = [0 .05 .10 .25])
cs = S.control_seconds; ci = find(abs(cs-0.10)<1e-12);
fprintf('control_seconds = %s, nominal index %d\n', mat2str(cs), ci);
fprintf('\n%-12s %8s %8s %8s %8s %7s %9s %9s %9s\n', ...
    'method','IGD','HV','Spacing','Spread','DSR','Dec(s)','selE(J)','selTmax(s)');
for a = 1:numel(algs)
    name = algs{a};
    R = S.all_scenario_results.(name);
    igd = R.IGD{1}; hv = R.HV{1}; sp = R.Spacing{1}; spr = R.Spread{1};
    D = S.slot_decisions.(name);
    nR = size(D,2); nS = size(D,3);
    met = false(nR,nS); dec = nan(nR,nS); E = nan(nR,nS); Tm = nan(nR,nS);
    for r = 1:nR
        for s = 1:nS
            e = D{1,r,s};
            if isempty(e), continue; end
            met(r,s) = e(ci).DeadlineMet;
            dec(r,s) = e(ci).DecisionSeconds;
            E(r,s) = e(ci).Energy;
            Tm(r,s) = e(ci).ExecutionTmax;
        end
    end
    fprintf('%-12s %8.4f %8.4f %8.4f %8.4f %6.1f%% %9.3f %9.2f %9.3f\n', ...
        name, mean(igd(:),'omitnan'), mean(hv(:),'omitnan'), ...
        mean(sp(:),'omitnan'), mean(spr(:),'omitnan'), 100*mean(met(:)), ...
        median(dec(:),'omitnan'), median(E(:),'omitnan'), ...
        median(Tm(:),'omitnan'));
    fprintf('   met %d/%d; selected E median (met only) %.2f; Tmax median (met only) %.3f\n', ...
        sum(met(:)), numel(met), median(E(met),'omitnan'), median(Tm(met),'omitnan'));
end
end
