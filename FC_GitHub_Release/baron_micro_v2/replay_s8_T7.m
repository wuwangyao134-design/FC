function replay_s8_T7()
% Replay the stored S8 fronts under a longer slot T.
% For each run-slot, apply the same rule as selectSlotSchedule:
%   feasible if DecisionSeconds + 0.10 + Tmax <= T; pick min energy, then min Tmax.
% The stored front was generated with Tslot = 5 s, so points with Tmax > 5 are
% absent. Results are therefore conservative: a true T-slot run has a larger
% feasible set (DSR >= replay, selected energy <= replay).
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project);
ck = fullfile(project,'R2_Calibrated_Results','20261203_002104', ...
    'RAW_CHECKPOINT_S8_run030.mat');
S = load(ck);
F  = S.current_scenario_all_run_final_fronts;   % {alg, slot, run} -> [n x 2]
TM = S.current_scenario_all_run_final_front_tmax; % {alg, slot, run} -> [n x 1]
D  = S.slot_decisions;
algs = {'MyNSGA_II','NSGA_II','MOEA_D','INSGA_II','NSGA_III','DRL_Baseline'};
nR = size(F,3); nS = size(F,2);   % checkpoint: {alg, slot, run}
ctrl = 0.10;

% build per-slot records once
rec = struct();
for a = 1:numel(algs)
    name = algs{a};
    pts = cell(nR,nS); dec = nan(nR,nS);
    for r = 1:nR
        for s = 1:nS
            obj = F{a,s,r}; tm = TM{a,s,r};
            if isempty(obj) || numel(tm) ~= size(obj,1)
                pts{r,s} = []; continue;
            end
            ni = FindNonDominatedSolutions(obj);
            pts{r,s} = [obj(ni,:), tm(ni)];
            d = D.(name){1,r,s};
            if ~isempty(d), dec(r,s) = d.DecisionSeconds; else, dec(r,s)=NaN; end
        end
    end
    rec.(name).pts = pts; rec.(name).dec = dec;
end

Ts = [5 6 7 8 10];
fprintf('\nReplay on stored T=5 fronts (conservative), control %.2f s\n', ctrl);
for a = 1:numel(algs)
    name = algs{a}; pts = rec.(name).pts; dec = rec.(name).dec;
    fprintf('\n--- %s (Decision median %.3f s) ---\n', name, ...
        median(dec(:),'omitnan'));
    fprintf('T(s)  DSR     nMet   E_med(J)  E_mean(J)  Tmax_med(s)  Delay_med(s)\n');
    for T = Ts
        Ek = nan(nR,nS); Tk = nan(nR,nS); Dk = nan(nR,nS); met = false(nR,nS);
        for r = 1:nR
            for s = 1:nS
                P = pts{r,s};
                if isempty(P) || isnan(dec(r,s)), continue; end
                ok = dec(r,s) + ctrl + P(:,3) <= T;
                if any(ok)
                    Q = P(ok,:);
                    [~,i] = min(Q(:,2));
                    met(r,s) = true;
                    Ek(r,s) = Q(i,2); Tk(r,s) = Q(i,3); Dk(r,s) = Q(i,1);
                end
            end
        end
        fprintf('%4.1f  %5.1f%%  %4d   %8.3f  %9.3f  %10.3f  %11.3f\n', ...
            T, 100*mean(met(:)), sum(met(:)), ...
            median(Ek(:),'omitnan'), mean(Ek(:),'omitnan'), ...
            median(Tk(:),'omitnan'), median(Dk(:),'omitnan'));
    end
end

% ---- paired comparison at T = 7 on the slots where MyNSGA meets ----
T = 7;
[Em, Tm, Mm] = pick(rec.MyNSGA_II, T, ctrl);
[Ed, Td, Md] = pick(rec.DRL_Baseline, T, ctrl);
[En, Tn, Mn] = pick(rec.NSGA_II, T, ctrl);
[E3, T3, M3] = pick(rec.NSGA_III, T, ctrl);
fprintf('\nPaired at T=7 on MyNSGA-met slots (n=%d):\n', sum(Mm(:)));
fprintf('  MyNSGA : E %.1f J, Tmax %.3f s\n', mean(Em(Mm),'omitnan'), mean(Tm(Mm),'omitnan'));
fprintf('  DRL    : E %.1f J, Tmax %.3f s (met %d/%d of these)\n', ...
    mean(Ed(Mm),'omitnan'), mean(Td(Mm),'omitnan'), sum(Md(Mm)), sum(Mm(:)));
fprintf('  NSGA-II: E %.1f J, Tmax %.3f s (met %d)\n', ...
    mean(En(Mm),'omitnan'), mean(Tn(Mm),'omitnan'), sum(Mn(Mm)));
fprintf('  NSGA3  : E %.1f J, Tmax %.3f s (met %d)\n', ...
    mean(E3(Mm),'omitnan'), mean(T3(Mm),'omitnan'), sum(M3(Mm)));
fprintf('  paired E MyNSGA - DRL: mean %+.2f J, MyNSGA lower in %d/%d\n', ...
    mean(Em(Mm)-Ed(Mm),'omitnan'), sum(Em(Mm) < Ed(Mm)), sum(Mm(:)));
end

function [E,T,M] = pick(rec, Tslot, ctrl)
pts = rec.pts; dec = rec.dec; [nR,nS] = size(dec);
E = nan(nR,nS); T = nan(nR,nS); M = false(nR,nS);
for r = 1:nR
    for s = 1:nS
        P = pts{r,s};
        if isempty(P) || isnan(dec(r,s)), continue; end
        ok = dec(r,s) + ctrl + P(:,3) <= Tslot;
        if any(ok)
            Q = P(ok,:); [~,i] = min(Q(:,2));
            M(r,s) = true; E(r,s) = Q(i,2); T(r,s) = Q(i,3);
        end
    end
end
end
