function out = run_v3_multi_gap()
% Multi-algorithm comparison on the 3x3 micro-instance:
% HMD, NSGA-II, INSGA-II, NSGA-III, MOEA/D, MODDPG vs certified exact front.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));

problem = make_micro_problem3([0.7e6 0.7e6 1.0e6], [4e9 4.5e9 5e9], 0.27);
S = load(fullfile(v2dir,'v3_exact.mat'));
exactFront = unique(round(S.out.Front, 4), 'rows', 'stable');
ideal = min(exactFront,[],1); nadir = max(exactFront,[],1);
range = max(nadir-ideal,1e-9);

base = struct('N',100,'T_max',75,'pc',0.9,'pm',0.05,'mu',20,'mum',20);
p_hmd = base; p_hmd.adaptive_enabled=true; p_hmd.hybrid_enabled=true;
p_hmd.memory_ratio=0; p_hmd.pm_min=0.01; p_hmd.pm_max=0.1;
p_hmd.mum_min=5; p_hmd.mum_max=20; p_hmd.eq8_enabled=true;
p_nsga = base; p_nsga.memory_ratio=0;
p_drl = struct('N',100,'drl_train_episodes',20000,'drl_batch_size',64, ...
    'drl_hidden',[128 64],'drl_actor_lr',1e-4,'drl_critic_lr',3e-4, ...
    'drl_preference_bins',21,'drl_elites_per_bin',4, ...
    'drl_inference_candidates_per_preference',8, ...
    'drl_inference_noise',[0.02 0.05 0.10]);

algNames = {'HMD','NSGA-II','MODDPG'};
runners = {@HMD_NSGA_II, @DNSGA_II, @REMODDPG_Baseline};
params = {p_hmd, p_nsga, p_drl};
seeds = 1:10;
weights = [0 0.25 0.5 0.75 1];

nA = numel(algNames); nS = numel(seeds);
igd = nan(nA,nS); gap = nan(nA,nS,numel(weights));
selE = nan(nA,nS); valid = false(nA,nS);
runTime = nan(nA,nS); trainTime = nan(nA,nS); inferTime = nan(nA,nS);

for a = 1:nA
    for k = 1:nS
        rng(seeds(k));
        tic;
        if strcmp(algNames{a},'MODDPG')
            evalc('[Pop,~,info] = REMODDPG_Baseline(problem, params{a}, []);');
            trainTime(a,k) = info.TrainingTime;
            inferTime(a,k) = info.InferenceTime;
            runTime(a,k) = trainTime(a,k) + inferTime(a,k);
        else
            evalc('Pop = feval(runners{a}, problem, params{a}, []);');
            runTime(a,k) = toc;
        end
        if ~strcmp(algNames{a},'MODDPG'), runTime(a,k) = toc; end
        [F, eSel] = extract_front(Pop, problem);
        if isempty(F), continue; end
        valid(a,k) = true;
        Fn = (F - ideal)./range;
        En = (exactFront - ideal)./range;
        d = 0;
        for i = 1:size(En,1)
            d = d + min(sqrt(sum((Fn-En(i,:)).^2,2)));
        end
        igd(a,k) = d/size(En,1);
        for w = 1:numel(weights)
            ww = weights(w);
            sH = ww*Fn(:,1) + (1-ww)*Fn(:,2);
            sE = ww*En(:,1) + (1-ww)*En(:,2);
            gap(a,k,w) = max(0, min(sH)-min(sE));
        end
        selE(a,k) = eSel;
    end
end

fprintf('\n===== 3x3 micro multi-algorithm gap (10 seeds) =====\n');
fprintf('%-10s %7s %10s %10s %10s %10s\n','algorithm','valid%','IGD','meanGap','selE','runtime_s');
for a = 1:nA
    fprintf('%-10s %6.0f%% %10.6f %10.6f %10.4f %10.2f\n', ...
        algNames{a}, 100*mean(valid(a,:)), mean(igd(a,:),'omitnan'), ...
        mean(mean(gap(a,:,:),3),'omitnan'), mean(selE(a,:),'omitnan'), ...
        mean(runTime(a,:),'omitnan'));
end
fprintf('exact min E = %.6f\n', min(exactFront(:,2)));
fprintf('\nPer-weight mean gaps:\n');
fprintf('%-10s','algorithm');
for w = 1:numel(weights), fprintf('%9.2f',weights(w)); end
fprintf('\n');
for a = 1:nA
    fprintf('%-10s',algNames{a});
    for w = 1:numel(weights)
        fprintf('%9.6f', mean(gap(a,:,w),'omitnan'));
    end
    fprintf('\n');
end

out.Algorithm = algNames; out.Seeds = seeds; out.ExactFront = exactFront;
out.IGD = igd; out.Gap = gap; out.SelectedE = selE; out.Valid = valid;
out.RunTime = runTime; out.TrainTime = trainTime; out.InferTime = inferTime;
save(fullfile(v2dir,'v3_multi_gap.mat'),'out','weights');
end

function [F, selEdeadline] = extract_front(Pop, problem)
F = []; selEdeadline = NaN;
if isempty(Pop), return; end
ev = EvaluateParticle(Pop, problem);
raw = ev.RawObjectives;
tm = reshape(ev.Tmax,[],1);
feas = ev.IsFeasible & all(isfinite(raw),2);
if ~any(feas), return; end
F = ndFilter(raw(feas,:));
fd = feas & (tm <= problem.Tslot);
if any(fd), selEdeadline = min(raw(fd,2)); end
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
