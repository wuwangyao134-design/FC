function bandwidth = repairScheduleBandwidth(requested, bounds, budget)
% Decode a single schedule in Hz, keeping relative shares on links
% that have not reached their lower bound.
    requested = requested(:)';
    lower = bounds(1, :);
    upper = bounds(2, :);
    if numel(requested) ~= numel(lower) || any(~isfinite(requested)) || ...
            any(~isfinite(bounds(:))) || any(lower < 0 | lower > upper) || ...
            ~isscalar(budget) || ~isfinite(budget) || sum(lower) > budget
        error('Bandwidth:InvalidAllocation', ...
            'Expected finite requests, ordered bounds and a feasible system budget.');
    end
    bandwidth = min(max(requested, lower), upper);
    if sum(bandwidth) <= budget
        return
    end
    if sum(lower) == budget
        bandwidth = lower;
        return
    end
    weights = bandwidth;
    free = true(size(bandwidth));
    remaining = budget;
    while any(free)
        scaled = weights(free) * (remaining / sum(weights(free)));
        atFloor = scaled < lower(free);
        if ~any(atFloor)
            bandwidth(free) = scaled;
            return
        end
        indices = find(free);
        fixed = indices(atFloor);
        bandwidth(fixed) = lower(fixed);
        free(fixed) = false;
        remaining = budget - sum(bandwidth(~free));
    end
end
