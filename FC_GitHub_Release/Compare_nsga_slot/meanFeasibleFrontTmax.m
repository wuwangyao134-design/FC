function [value, indices] = meanFeasibleFrontTmax(archive)
% One run, one slot. Objectives carry the evaluator's 1e9 infeasibility
% penalty. MOEA/D may supply its entire population instead of a first front.
    value = NaN;
    indices = [];
    if isempty(archive)
        return
    end
    objectives = vertcat(archive.Objectives);
    tmax = reshape([archive.Tmax], [], 1);
    feasible = all(isfinite(objectives) & objectives < 1e9, 2);
    if isfield(archive, 'IsFeasible')
        feasible = feasible & reshape([archive.IsFeasible], [], 1);
    end
    front = FindNonDominatedSolutions(objectives(feasible, :));
    if ~isempty(front)
        valid = find(feasible);
        indices = valid(front);
        assert(all(isfinite(tmax(indices))), 'Missing Tmax on a feasible front.');
        value = mean(tmax(indices));
    end
end
