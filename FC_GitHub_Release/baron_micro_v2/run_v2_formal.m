function out = run_v2_formal()
% Formal micro-instance v2:
%   I=2, M=2, fixed deployment, InF-DH + radio + kappa.
%   tasks=[5,8] Mbit, Btot=10 MHz, Tslot=2 s.
%   Same-node assignments are infeasible by service time (2.6 s > 2 s),
%   so the exact partition reduces to the two one-to-one assignments.
%   BARON solves bandwidth for energy / delay / balanced weight.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));
scratch = fullfile(v2dir, 'baron_scratch');
if ~exist(scratch, 'dir'), mkdir(scratch); end

problem = make_micro_problem([5e6 8e6], 10e6, 2.5);
problem.fogNodeProperties.cpu_cycle_rate = [4e9 5e9];
fprintf('Formal micro: tasks=[5 8] Mbit, Btot=%.0f MHz, Tslot=%.1f s, CPU=[4 5] GHz\n', ...
    problem.systemTotalBandwidth/1e6, problem.Tslot);
serviceBest = sum(problem.terminalProperties.task_sizes * problem.cyclesPerBit) / ...
    max(problem.fogNodeProperties.cpu_cycle_rate);
fprintf('Same-node service-time lower bound: %.3f s (infeasible if > %.1f s)\n', ...
    serviceBest, problem.Tslot);

assignments = [1 2; 2 1];
lb = problem.bounds.bandwidth(1,:)' / 1e6;
ub = problem.bounds.bandwidth(2,:)' / 1e6;
Btot = problem.systemTotalBandwidth / 1e6;
x0 = [Btot/2; Btot/2];
opts = baronset('PrLevel', 0, 'MaxTime', 120, 'EpsA', 1e-7, ...
    'EpsR', 1e-7, 'barscratch', scratch);

pts = [];
for a = 1:size(assignments,1)
    off = assignments(a,:);
    fprintf('\nAssignment off=[%d %d]\n', off(1), off(2));

    % Energy anchor
    [xE, fE, exitE, infoE] = baron( ...
        @(x) obj_energy(x, off, problem), [1 1], Btot, Btot, ...
        lb, ub, @(x) cons_deadline(x, off, problem), ...
        -Inf(2,1), zeros(2,1), [], x0, opts);
    if ~isempty(xE) && exitE == 1
        [f1, f2, ~, ~] = baron_physics_1to1(xE(:)', off, problem);
        dE = double((f1+f2)/2);
        fprintf('  energy: E=%.6f  mean=%.6f  b=[%.4f %.4f] MHz  exit=%d  wall=%.2f\n', ...
            fE, dE, xE(1), xE(2), exitE, infoE.Wall_Time);
        pts = [pts; dE fE xE' exitE infoE.Lower_Bound infoE.Upper_Bound]; %#ok<AGROW>
    else
        fprintf('  energy: NOT CERTIFIED (exit=%d, empty=%d)\n', exitE, isempty(xE));
    end

    % Delay anchor
    [xD, fD, exitD, infoD] = baron( ...
        @(x) obj_delay(x, off, problem), [1 1], Btot, Btot, ...
        lb, ub, @(x) cons_deadline(x, off, problem), ...
        -Inf(2,1), zeros(2,1), [], x0, opts);
    if ~isempty(xD) && exitD == 1
        [g1, g2, e1, e2] = baron_physics_1to1(xD(:)', off, problem);
        dD = double((g1+g2)/2);
        ED = double(e1+e2);
        fprintf('  delay:  E=%.6f  mean=%.6f  b=[%.4f %.4f] MHz  exit=%d  wall=%.2f\n', ...
            ED, dD, xD(1), xD(2), exitD, infoD.Wall_Time);
        pts = [pts; dD ED xD' exitD infoD.Lower_Bound infoD.Upper_Bound]; %#ok<AGROW>
    else
        fprintf('  delay: NOT CERTIFIED (exit=%d, empty=%d)\n', exitD, isempty(xD));
    end
end

% Nondominated set in (mean delay, energy)
P = pts(:,1:2);
keep = true(size(P,1),1);
for i = 1:size(P,1)
    dom = all(P <= P(i,:),2) & any(P < P(i,:),2);
    if any(dom), keep(i) = false; end
end
front = P(keep,:);
front = sortrows(front,1);
fprintf('\nExact nondominated points (mean delay, energy):\n');
disp(front);
out.Points = pts;
out.Front = front;
save(fullfile(v2dir,'v2_exact.mat'),'out');
end

function f = obj_energy(x, off, problem)
[~, ~, e1, e2] = baron_physics_1to1(x, off, problem);
f = e1 + e2;
end

function f = obj_delay(x, off, problem)
[f1, f2, ~, ~] = baron_physics_1to1(x, off, problem);
f = (f1 + f2)/2;
end

function f = obj_weighted(x, off, problem, w, idealD, idealE, rangeD, rangeE)
[f1, f2, e1, e2] = baron_physics_1to1(x, off, problem);
f = w*((f1+f2)/2 - idealD)/rangeD + (1-w)*((e1+e2) - idealE)/rangeE;
end

function c = cons_deadline(x, off, problem)
[f1, f2, ~, ~] = baron_physics_1to1(x, off, problem);
c = [f1 - problem.Tslot; f2 - problem.Tslot];
end
