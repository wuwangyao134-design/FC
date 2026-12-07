function out = run_v3_formal()
% 3x3 one-to-one micro-instance: certified per-weight bounds.
% Same-node assignments are excluded by the service-time bound; only the six
% permutations are enumerated.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));
scratch = fullfile(v2dir,'baron_scratch');
if ~exist(scratch,'dir'), mkdir(scratch); end

problem = make_micro_problem3([0.7e6 0.7e6 1.0e6], [4e9 4.5e9 5e9], 0.27);
fprintf('3x3 micro: tasks=[0.7 0.7 1.0] Mbit, Tslot=%.2f s, CPU=[4 4.5 5] GHz\n', ...
    problem.Tslot);
fprintf('Service bounds: single max=%.3f s, pair min at max CPU=%.3f s\n', ...
    max(problem.terminalProperties.task_sizes*problem.cyclesPerBit)/min(problem.fogNodeProperties.cpu_cycle_rate), ...
    (sum(problem.terminalProperties.task_sizes(1:2))*problem.cyclesPerBit)/max(problem.fogNodeProperties.cpu_cycle_rate));

perm3 = perms(1:3);
lb = problem.bounds.bandwidth(1,:)'/1e6;
ub = problem.bounds.bandwidth(2,:)'/1e6;
Btot = problem.systemTotalBandwidth/1e6;
x0 = repmat(Btot/3,3,1);
opts = baronset('PrLevel',0,'MaxTime',30,'EpsA',1e-7,'EpsR',1e-7, ...
    'barscratch',scratch);

% Anchors
anchors = [];
for a = 1:size(perm3,1)
    off = perm3(a,:);
    for mode = {'energy','delay'}
        if strcmp(mode{1},'energy')
            fun = @(x) obj_energy3(x,off,problem);
        else
            fun = @(x) obj_delay3(x,off,problem);
        end
        [x,f,exit,info] = baron(fun,[1 1 1],Btot,Btot,lb,ub, ...
            @(x) cons3(x,off,problem),-Inf(3,1),zeros(3,1),[],x0,opts);
        if ~isempty(x) && exit == 1
            [f1,f2,f3,e1,e2,e3] = baron_physics_perm3(x,off,problem);
            d = double((f1+f2+f3)/3); e = double(e1+e2+e3);
            anchors = [anchors; d e a double(strcmp(mode{1},'energy'))]; %#ok<AGROW>
            fprintf('  anchor off=[%d %d %d] %-6s d=%.4f E=%.4f exit=%d\n', ...
                off(1),off(2),off(3),mode{1},d,e,exit);
        else
            fprintf('  anchor off=[%d %d %d] %-6s NOT CERTIFIED exit=%d\n', ...
                off(1),off(2),off(3),mode{1},exit);
        end
    end
end
if isempty(anchors), error('v3:NoAnchors','No certified anchors.'); end
ideal = min(anchors(:,1:2),[],1);
nadir = max(anchors(:,1:2),[],1);
range = max(nadir-ideal,1e-9);

weights = 0:0.1:1;
perWeight = nan(numel(weights),5);
points = anchors(:,1:2);

for wi = 1:numel(weights)
    w = weights(wi);
    glb = Inf; gub = Inf; bestOff = []; statuses = 0;
    for a = 1:size(perm3,1)
        off = perm3(a,:);
        fun = @(x) obj_weighted3(x,off,problem,w,ideal,range);
        [x,f,exit,info] = baron(fun,[1 1 1],Btot,Btot,lb,ub, ...
            @(x) cons3(x,off,problem),-Inf(3,1),zeros(3,1),[],x0,opts);
        if ~isempty(x) && exit == 1
            statuses = statuses + 1;
            glb = min(glb, info.Lower_Bound);
            if f < gub
                gub = f; bestOff = off;
                [f1,f2,f3,e1,e2,e3] = baron_physics_perm3(x,off,problem);
                points = [points; double((f1+f2+f3)/3), double(e1+e2+e3)]; %#ok<AGROW>
            end
        end
    end
    perWeight(wi,:) = [w glb gub statuses, 0];
    fprintf('  w=%.1f  LB=%.6f  UB=%.6f  certified=%d/6  off=%s\n', ...
        w, glb, gub, statuses, mat2str(bestOff));
end

P = points;
keep = true(size(P,1),1);
for i = 1:size(P,1)
    dom = all(P <= P(i,:),2) & any(P < P(i,:),2);
    if any(dom), keep(i) = false; end
end
front = sortrows(P(keep,:),1);
fprintf('\nExact front (3x3):\n'); disp(front);

out.Problem = problem;
out.Anchors = anchors;
out.PerWeight = perWeight;
out.Points = points;
out.Front = front;
save(fullfile(v2dir,'v3_exact.mat'),'out');
end

function f = obj_energy3(x,off,problem)
[~,~,~,e1,e2,e3] = baron_physics_perm3(x,off,problem);
f = e1+e2+e3;
end

function f = obj_delay3(x,off,problem)
[f1,f2,f3,~,~,~] = baron_physics_perm3(x,off,problem);
f = (f1+f2+f3)/3;
end

function f = obj_weighted3(x,off,problem,w,ideal,range)
[f1,f2,f3,e1,e2,e3] = baron_physics_perm3(x,off,problem);
d = (f1+f2+f3)/3; e = e1+e2+e3;
f = w*(d-ideal(1))/range(1) + (1-w)*(e-ideal(2))/range(2);
end

function c = cons3(x,off,problem)
[f1,f2,f3,~,~,~] = baron_physics_perm3(x,off,problem);
c = [f1-problem.Tslot; f2-problem.Tslot; f3-problem.Tslot];
end
