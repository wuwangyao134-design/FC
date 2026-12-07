function [Tmax, meanDelay, energy] = micro_physics(bandwidth, offloading, problem)
% Physics for the fixed-deployment micro-instance, matching EvaluateParticle:
% InF-DH link table + radio transmission energy + kappa computation energy.
% bandwidth/offloading are 1 x I row vectors.

bandwidth = reshape(bandwidth, 1, []);
offloading = reshape(offloading, 1, []);
I = problem.nTerminals;
M = problem.nFogNodes;

if ~isfield(problem, 'fixedFactoryLinks')
    error('micro:MissingLinks', 'problem.fixedFactoryLinks is required.');
end
links = problem.fixedFactoryLinks;
if any(~links.inRange(sub2ind(size(links.loss), 1:I, offloading)))
    Tmax = Inf; meanDelay = Inf; energy = Inf; return;
end

taskSizes = problem.terminalProperties.task_sizes;
PtDbm = problem.terminalProperties.Pt_dbm;
cpu = problem.fogNodeProperties.cpu_cycle_rate;
cyclesPerBit = problem.cyclesPerBit;
kappa = problem.radio.kappa;
ulShare = problem.radio.uplinkShare;

tTrans = zeros(1, I);
arrival = zeros(1, I);
Etrans = zeros(1, I);
Ecomp = zeros(1, I);
compTime = zeros(1, I);

for i = 1:I
    node = offloading(i);
    PL = links.loss(i, node);
    prop = links.propagation(i, node);
    noiseDbm = -174 + 10*log10(bandwidth(i)) + 5;
    snr = 10^((PtDbm(i) - PL - noiseDbm)/10);
    capacity = bandwidth(i) * log2(1 + snr);
    if ~isfinite(capacity) || capacity <= 0
        Tmax = Inf; meanDelay = Inf; energy = Inf; return;
    end
    airtime = taskSizes(i) / capacity;
    tTrans(i) = airtime / ulShare;
    arrival(i) = tTrans(i) + prop;
    Etrans(i) = problem.radio.uplinkWatts(i) * airtime + ...
        problem.radio.connectedWatts * (tTrans(i) - airtime);
    taskCycles = taskSizes(i) * cyclesPerBit;
    compTime(i) = taskCycles / cpu(node);
    Ecomp(i) = kappa * cpu(node)^2 * taskCycles;
end

finish = zeros(1, I);
for node = 1:M
    idx = find(offloading == node);
    if isempty(idx), continue; end
    [~, ord] = sort(arrival(idx));
    idx = idx(ord);
    last = 0;
    for j = 1:numel(idx)
        st = max(arrival(idx(j)), last);
        finish(idx(j)) = st + compTime(idx(j));
        last = finish(idx(j));
    end
end

Tmax = max(finish);
meanDelay = mean(finish);
energy = sum(Etrans + Ecomp);
end
