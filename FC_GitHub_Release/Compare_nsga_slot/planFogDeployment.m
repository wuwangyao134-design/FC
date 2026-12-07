function [problem, plan] = planFogDeployment(problem, params, seed, solver)
% Optimize a layout once using a channel realization drawn before operation.
% The optional solver lets M4 run each method under a common search budget.
    if nargin < 4
        solver = @HMD_NSGA_II;
        params.hybrid_enabled = true;
        params.adaptive_enabled = true;
    end
    clock = tic;
    original = rng;
    restore = onCleanup(@() rng(original));
    if isfield(problem,'fixedDeployment')
        problem = rmfield(problem,'fixedDeployment');
    end
    planning = configureFactoryChannel(problem,seed);
    rng(seed,'twister');
    params.memory_ratio = 0;
    budget = params.N * (params.T_max + 1);
    evaluations = 0;
    evaluator = planning.objFunc;
    planning.objFunc = @countEvaluation;
    trainingEvaluations = 0;
    drlTrainingEpisodes = NaN;
    if isequal(solver,@REMODDPG_Baseline)
        % Reserve one scale sample budget and the maximum inference pool.
        % Inference deduplication can leave part of the budget unused.
        params.drl_scale_samples = 128;
        poolLimit = params.N * max(1,round(params.drl_inference_candidates_per_preference));
        drlTrainingEpisodes = min(params.drl_train_episodes, ...
            budget - params.drl_scale_samples - poolLimit);
        assert(drlTrainingEpisodes >= 1,'Offline budget is too small for MODDPG.');
        params.drl_train_episodes = drlTrainingEpisodes;
        [pop,~,info] = solver(planning,params,[]);
        trainingEvaluations = info.TrainingEvaluations;
        assert(evaluations == trainingEvaluations + info.InferenceEvaluations, ...
            'MODDPG reported a different planning evaluation count.');
    else
        pop = solver(planning,params,[]);
        assert(evaluations == budget,'Unexpected evolutionary planning evaluation count.');
    end
    assert(~isempty(pop),'Planning returned no candidate layouts.');
    result = evaluator(pop,planning);
    violation = result.ConstraintViolation;
    violation(result.IsFeasible) = 0;
    [~,order] = sortrows([violation, result.RawObjectives(:,2), result.Tmax],[1 2 3]);
    best = order(1);
    problem.fixedDeployment = pop(best).Position.deployment;
    problem.initial_fog_deployment_flat = problem.fixedDeployment;
    problem.initial_fog_positions_matrix = reshape(problem.fixedDeployment,2,[])';
    plan = struct('XY',problem.initial_fog_positions_matrix,'Seed',seed, ...
        'FeasiblePlanningSchedule',result.IsFeasible(best), ...
        'Violation',violation(best),'Seconds',toc(clock), ...
        'SelectedPosition',pop(best).Position, ...
        'Objectives',result.RawObjectives(best,:), 'ExecutionTmax',result.Tmax(best), ...
        'EvaluationBudget',budget,'SearchEvaluations',evaluations, ...
        'ValidationEvaluations',numel(pop),'TrainingEvaluations',trainingEvaluations, ...
        'DRLTrainingEpisodes',drlTrainingEpisodes);

    function scores = countEvaluation(candidates, context)
        if isfield(candidates,'Position')
            count = numel(candidates);
        else
            count = 1;
        end
        evaluations = evaluations + count;
        assert(evaluations <= budget,'Planning exceeded the candidate evaluation budget.');
        scores = evaluator(candidates,context);
    end
end
