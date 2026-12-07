function output_file = ReprocessNormalizedMetrics(input_file)
%REPROCESSNORMALIZEDMETRICS Recompute multi-objective metrics without rerunning algorithms.
%   Each scenario-slot pair uses one ideal/worst pair shared by all
%   algorithms and all independent runs. IGD, HV, Spacing, and Spread are
%   evaluated in the normalized objective space; Runtime and Tmax remain in
%   their original physical units.

    if nargin < 1 || isempty(input_file)
        error('ReprocessNormalizedMetrics:MissingInput', ...
            '请传入已完成实验的 MAT 文件绝对路径。');
    end
    if ~isfile(input_file)
        error('ReprocessNormalizedMetrics:FileNotFound', ...
            '找不到结果文件: %s', input_file);
    end

    data = load(input_file);
    required = {'all_scenario_results', ...
                'current_scenario_all_run_final_fronts', ...
                'alg_names_for_results', 'experimental_scenarios', ...
                'nSlots', 'num_stat_runs'};
    for k = 1:numel(required)
        if ~isfield(data, required{k})
            error('ReprocessNormalizedMetrics:MissingVariable', ...
                '结果文件缺少变量 %s。', required{k});
        end
    end

    % M4 目前每个结果文件保存一个场景的前沿数组。
    if numel(data.experimental_scenarios) ~= 1
        error('ReprocessNormalizedMetrics:OneScenarioPerFile', ...
            '该后处理函数要求每个 MAT 文件只包含一个场景。');
    end

    s_idx = 1;
    n_algs = numel(data.alg_names_for_results);
    n_runs = data.num_stat_runs;
    n_slots = data.nSlots;
    fronts = data.current_scenario_all_run_final_fronts;

    normalized_reference_fronts = cell(n_runs, n_slots);
    raw_reference_fronts = cell(n_runs, n_slots);
    normalization_bounds = repmat(struct( ...
        'IdealPoint', [], 'WorstPoint', [], 'ObjectiveRange', [], ...
        'HVReferencePoint', [1.1, 1.1]), n_slots, 1);

    fprintf('\n开始重算归一化指标: %s\n', input_file);
    for t_slot = 1:n_slots
        % 场景-时隙级全局池：所有算法 x 所有独立运行。
        scenario_slot_pool = [];
        for r_idx = 1:n_runs
            for alg_idx = 1:n_algs
                z = filter_valid(fronts{alg_idx, t_slot, r_idx});
                scenario_slot_pool = [scenario_slot_pool; z]; %#ok<AGROW>
            end
        end
        if isempty(scenario_slot_pool)
            error('ReprocessNormalizedMetrics:NoValidObjectives', ...
                '时隙 %d 没有有效目标值。', t_slot);
        end

        ideal_point = min(scenario_slot_pool, [], 1);
        worst_point = max(scenario_slot_pool, [], 1);
        objective_range = worst_point - ideal_point;
        objective_range(objective_range < 1e-12) = 1;
        hv_reference_point = [1.1, 1.1];

        normalization_bounds(t_slot).IdealPoint = ideal_point;
        normalization_bounds(t_slot).WorstPoint = worst_point;
        normalization_bounds(t_slot).ObjectiveRange = objective_range;
        normalization_bounds(t_slot).HVReferencePoint = hv_reference_point;

        for r_idx = 1:n_runs
            run_pool = [];
            for alg_idx = 1:n_algs
                run_pool = [run_pool; filter_valid(fronts{alg_idx, t_slot, r_idx})]; %#ok<AGROW>
            end

            raw_ref = [];
            if ~isempty(run_pool)
                nd_idx = FindNonDominatedSolutions(run_pool);
                raw_ref = run_pool(nd_idx, :);
                raw_ref = unique(raw_ref, 'rows', 'stable');
                [~, order] = sort(raw_ref(:, 1));
                raw_ref = raw_ref(order, :);
            end
            norm_ref = normalize_objectives(raw_ref, ideal_point, objective_range);
            raw_reference_fronts{r_idx, t_slot} = raw_ref;
            normalized_reference_fronts{r_idx, t_slot} = norm_ref;

            for alg_idx = 1:n_algs
                alg_name = data.alg_names_for_results{alg_idx};
                raw_archive = filter_valid(fronts{alg_idx, t_slot, r_idx});
                raw_archive = unique(raw_archive, 'rows', 'stable');
                raw_archive = raw_archive(FindNonDominatedSolutions(raw_archive), :);
                norm_archive = normalize_objectives(raw_archive, ideal_point, objective_range);
                runtime_val = data.all_scenario_results.(alg_name).Runtime{s_idx}(r_idx, t_slot);
                archive = create_archive(norm_archive, runtime_val);
                metrics = CalculateMetricsOnly(archive, norm_ref, hv_reference_point);

                data.all_scenario_results.(alg_name).IGD{s_idx}(r_idx, t_slot) = metrics.IGD;
                data.all_scenario_results.(alg_name).HV{s_idx}(r_idx, t_slot) = metrics.HV;
                data.all_scenario_results.(alg_name).Spacing{s_idx}(r_idx, t_slot) = metrics.Spacing;
                data.all_scenario_results.(alg_name).Spread{s_idx}(r_idx, t_slot) = metrics.Spread;
                data.all_scenario_results.(alg_name).NumFeasibleSolutions{s_idx}(r_idx, t_slot) = ...
                    metrics.NumFeasibleSolutions;
            end
        end

        fprintf('  时隙 %d/%d: ideal=[%.6g %.6g], worst=[%.6g %.6g]\n', ...
            t_slot, n_slots, ideal_point(1), ideal_point(2), ...
            worst_point(1), worst_point(2));
    end

    data.all_reference_fronts = {raw_reference_fronts};
    data.all_normalized_reference_fronts = {normalized_reference_fronts};
    data.all_metric_normalization_bounds = {normalization_bounds};
    data.statistical_results_to_save = build_summary(data, s_idx);

    [folder, name] = fileparts(input_file);
    output_file = fullfile(folder, [name, '_NormalizedMetrics.mat']);
    save(output_file, '-struct', 'data', '-v7.3');
    fprintf('归一化指标已保存到: %s\n', output_file);
end

function z = filter_valid(z)
    if isempty(z)
        z = zeros(0, 2);
        return;
    end
    valid = ~any(z >= 1e9 | isnan(z) | isinf(z), 2);
    z = z(valid, :);
end

function z_norm = normalize_objectives(z, ideal_point, objective_range)
    if isempty(z)
        z_norm = zeros(0, numel(ideal_point));
    else
        z_norm = (z - ideal_point) ./ objective_range;
    end
end

function archive = create_archive(objectives, runtime_val)
    if isempty(objectives)
        archive = [];
        return;
    end
    archive = repmat(struct('Objectives', [], 'RunTime', runtime_val), ...
        size(objectives, 1), 1);
    for k = 1:size(objectives, 1)
        archive(k).Objectives = objectives(k, :);
    end
end

function summary = build_summary(data, s_idx)
    config = data.experimental_scenarios{s_idx};
    if isfield(data, 'scenario_id')
        displayed_scenario_id = data.scenario_id;
    else
        displayed_scenario_id = s_idx;
    end
    scenario_name = sprintf('S%d_I%d_M%d_R2%dx%d', ...
        displayed_scenario_id, config{1}, config{2}, config{3}, config{4});
    slot_name = sprintf('Slot_%d', data.nSlots);
    summary = struct();

    for k = 1:numel(data.alg_names_for_results)
        alg = data.alg_names_for_results{k};
        dst = struct();
        if isfield(data, 'statistical_results_to_save') && ...
                isfield(data.statistical_results_to_save, scenario_name) && ...
                isfield(data.statistical_results_to_save.(scenario_name), slot_name) && ...
                isfield(data.statistical_results_to_save.(scenario_name).(slot_name), alg)
            % Preserve deployment/training costs and timing definitions when
            % only the objective-space indicators are being recomputed.
            dst = data.statistical_results_to_save.(scenario_name).(slot_name).(alg);
        end
        metric_pairs = {'IGD','IGD'; 'HV','HV'; 'Spacing','Spacing'; ...
                        'Spread','Spread'; 'Runtime','Runtime'; 'Tmax','Tmax'};
        for q = 1:size(metric_pairs, 1)
            field = metric_pairs{q, 1};
            prefix = metric_pairs{q, 2};
            values = data.all_scenario_results.(alg).(field){s_idx}(:, data.nSlots);
            dst.([prefix '_avg']) = mean(values, 'omitnan');
            dst.([prefix '_std']) = std(values, 'omitnan');
        end
        n_values = data.all_scenario_results.(alg).NumFeasibleSolutions{s_idx}(:, data.nSlots);
        dst.NumFeasibleSolutions_avg = mean(n_values, 'omitnan');
        summary.(scenario_name).(slot_name).(alg) = dst;
    end
end
