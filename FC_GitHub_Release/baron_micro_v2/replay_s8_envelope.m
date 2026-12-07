function replay_s8_envelope()
% S8 front-level epsilon-constraint envelope from the stored 5-s fronts:
%   min E  s.t.  Tmax <= cap     (time-independent; no decision latency)
% Compares coverage and selected energy across methods at several caps.
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project);
ck = fullfile(project,'R2_Calibrated_Results','20261203_002104', ...
    'RAW_CHECKPOINT_S8_run030.mat');
S = load(ck);
F  = S.current_scenario_all_run_final_fronts;
TM = S.current_scenario_all_run_final_front_tmax;
algs = {'MyNSGA_II','NSGA_II','MOEA_D','INSGA_II','NSGA_III','DRL_Baseline'};
nR = size(F,3); nS = size(F,2);
caps = [3.0 3.5 4.0 4.5 5.0];
E = cell(numel(algs),numel(caps)); % [nR x nS] min energy per slot
for a = 1:numel(algs)
    for c = 1:numel(caps)
        Ek = nan(nR,nS);
        for r = 1:nR
            for s = 1:nS
                obj = F{a,s,r}; tm = TM{a,s,r};
                if isempty(obj) || numel(tm) ~= size(obj,1), continue; end
                ni = FindNonDominatedSolutions(obj);
                P = [obj(ni,:), tm(ni)];
                ok = P(:,3) <= caps(c);
                if any(ok), Ek(r,s) = min(P(ok,2)); end
            end
        end
        E{a,c} = Ek;
    end
end
fprintf('\nS8 epsilon-envelope: min E s.t. Tmax <= cap (stored 5-s fronts, no decision time)\n');
for c = 1:numel(caps)
    fprintf('\ncap = %.1f s\n', caps(c));
    fprintf('%-12s %9s %10s %10s %9s\n','method','coverage','E_med(J)','E_mean(J)','vs MyNSGA');
    base = E{1,c};
    for a = 1:numel(algs)
        Ek = E{a,c};
        cov = mean(isfinite(Ek(:)));
        pair = isfinite(Ek) & isfinite(base);
        win = mean(Ek(pair) < base(pair));
        fprintf('%-12s %8.1f%% %10.2f %10.2f %8.1f%%\n', algs{a}, 100*cov, ...
            median(Ek(:),'omitnan'), mean(Ek(:),'omitnan'), 100*win);
    end
end
% pooled (all slots pooled) at cap 5
fprintf('\nPooled min-E at cap 5 s (all slots, J):\n');
for a = 1:numel(algs)
    Ek = E{a,5};
    fprintf('  %-12s median %.2f  mean %.2f\n', algs{a}, ...
        median(Ek(:),'omitnan'), mean(Ek(:),'omitnan'));
end
end
