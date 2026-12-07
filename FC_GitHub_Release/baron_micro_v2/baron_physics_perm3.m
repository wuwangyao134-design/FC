function [f1, f2, f3, e1, e2, e3] = baron_physics_perm3(bandwidthMHz, off, problem)
% BARON-compatible scalar expressions for a 3x3 one-to-one assignment.
% No FCFS sorting/max is needed because each FN receives exactly one task.

[f1, e1] = one_terminal(bandwidthMHz, 1, off(1), problem);
[f2, e2] = one_terminal(bandwidthMHz, 2, off(2), problem);
[f3, e3] = one_terminal(bandwidthMHz, 3, off(3), problem);
end

function [f, e] = one_terminal(bandwidthMHz, i, node, problem)
bandwidth = bandwidthMHz(i) * 1e6;
links = problem.fixedFactoryLinks;
taskSize = problem.terminalProperties.task_sizes(i);
PtDbm = problem.terminalProperties.Pt_dbm(i);
cpu = problem.fogNodeProperties.cpu_cycle_rate(node);
cyclesPerBit = problem.cyclesPerBit;
kappa = problem.radio.kappa;

PL = links.loss(i, node);
prop = links.propagation(i, node);
noiseDbm = -174 + 10*log(bandwidth)/log(10) + 5;
snr = exp(log(10)*(PtDbm - PL - noiseDbm)/10);
capacity = bandwidth * log(1 + snr) / log(2);
tTrans = taskSize / capacity;
taskCycles = taskSize * cyclesPerBit;
compTime = taskCycles / cpu;

f = tTrans + prop + compTime;
e = problem.radio.uplinkWatts(i) * tTrans + kappa * cpu^2 * taskCycles;
end
