function population = storeScheduleEvaluation(population, result)
% Store the allocation actually used to compute the objectives and Tmax.
    hasBandwidth = isfield(result, 'EffectiveBandwidth');
    for i = 1:numel(population)
        population(i).Objectives = result.Objectives(i, :);
        population(i).Tmax = result.Tmax(i);
        if hasBandwidth
            population(i).Position.bandwidth = result.EffectiveBandwidth(i, :);
        end
    end
end
