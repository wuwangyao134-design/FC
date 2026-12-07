% =========================================================================
% 论文发表级：S1--S8 Pareto前沿自动检索与批量导出
%
% 修改记录：
% [绘图修改-01 | 2026-09-22]
% 原因：原plotS2.m排除了S2，并且仅识别固定名称S1.mat、S3.mat等文件，
% 无法找到ExperimentResults_Output日期子目录中的时间戳结果文件。
% 本脚本递归查找每个场景最新的正式结果，并分别导出S1--S8 PDF。
% [绘图修改-02 | 2026-09-24]
% 原因：S1--S8的30次独立运行均已完成，将批量绘图范围扩展至全部场景；
% 其余文件检索、代表轮次选择、绘图样式和导出方法均保持不变。
% =========================================================================
clc; clear; close all;

%% 0. 全局环境与路径
set(0, 'DefaultTextInterpreter', 'latex');
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');

base_folder = "E:\guthub-matlab\第二篇论文代码\leachkmeans-master\Compare_nsga_slot\R2_Calibrated_Results";
save_folder = "D:\mat\IEEE Internet\ITOJ -Major";
if ~exist(save_folder, 'dir'), mkdir(save_folder); end

algonames_legend = { ...
    'Ours (HMD-NSGA-II)', 'NSGA-II', 'MOEA/D', ...
    'INSGA-II', 'NSGA-III', 'MODDPG'};
algonames_data = { ...
    'MyNSGA_II', 'NSGA_II', 'MOEA_D', ...
    'INSGA_II', 'NSGA_III', 'DRL_Baseline'};
final_slot_idx = 10;

colors = [
    0.70, 0.10, 0.55;
    0.00, 0.40, 0.80;
    0.00, 0.80, 0.10;
    0.00, 0.55, 0.55;
    1.00, 0.00, 1.00;
    0.60, 0.20, 0.20
];
font_size = 11;

%% 1. 绘制已完成的S1--S8（主文Fig. 8按序标(a)--(f)，补充材料S2/S4不加字母前缀）
target_scenarios = 1:8;
sub_labels = {'(a)', '', '(b)', '', '(c)', '(d)', '(e)', '(f)'};
supp_folder = fullfile(save_folder, 'supp_figures');
if ~exist(supp_folder, 'dir'), mkdir(supp_folder); end

for loop_idx = 1:numel(target_scenarios)
    scenario_id = target_scenarios(loop_idx);
    current_label = sub_labels{loop_idx};

    % [绘图修改-01] 递归查找日期子目录，选择当前场景最后生成的结果文件。
    search_pattern = sprintf( ...
        'Experiment_Statistical_Results_S%d_*_Slot%d_*.mat', ...
        scenario_id, final_slot_idx);
    matched_files = dir(fullfile(base_folder, '**', search_pattern));
    raw_result_mask = ~contains({matched_files.name}, '_NormalizedMetrics');
    if any(raw_result_mask)
        matched_files = matched_files(raw_result_mask);
    end
    % [绘图修改-01] 优先采用原始实验结果，避免误选后处理生成的派生MAT文件。
    if isempty(matched_files)
        fprintf('跳过S%d：在%s中未找到%s。\n', ...
            scenario_id, base_folder, search_pattern);
        continue;
    end
    [~, latest_index] = max([matched_files.datenum]);
    full_path = fullfile( ...
        matched_files(latest_index).folder, matched_files(latest_index).name);
    fprintf('正在处理%s S%d：%s\n', ...
        current_label, scenario_id, full_path);

    data_struct = load(full_path);
    required_fields = { ...
        'all_scenario_results', 'all_reference_fronts', ...
        'current_scenario_all_run_final_fronts'};
    for required_index = 1:numel(required_fields)
        if ~isfield(data_struct, required_fields{required_index})
            error('plotS3:MissingField', ...
                '文件缺少字段%s：%s', ...
                required_fields{required_index}, full_path);
        end
    end

    % 每个当前正式结果文件只保存一个场景，因此通常使用索引1；同时兼容
    % 旧版将多个场景写入同一文件的结构。
    if numel(data_struct.all_reference_fronts) >= scenario_id && ...
            ~isempty(data_struct.all_reference_fronts{scenario_id})
        data_s_idx = scenario_id;
    else
        data_s_idx = 1;
    end

    % 使用HMD-NSGA-II的HV中位数轮次锁定同一个蒙特卡洛环境。
    % 所有算法和参考前沿均绘制该轮，避免跨环境拼接。
    hv_values = data_struct.all_scenario_results.MyNSGA_II.HV{data_s_idx} ...
        (:, final_slot_idx);
    valid_runs = find(isfinite(hv_values));
    if isempty(valid_runs)
        target_run_idx = 1;
    else
        median_hv = median(hv_values(valid_runs));
        [~, local_index] = min(abs(hv_values(valid_runs) - median_hv));
        target_run_idx = valid_runs(local_index);
    end
    fprintf('  代表性环境：Run %d（HMD-NSGA-II HV最接近中位数）\n', ...
        target_run_idx);

    %% 2. 绘制参考前沿和各算法前沿
    fig = figure('Color', 'w', 'Units', 'inches', ...
        'Position', [2, 2, 4.5, 3.5], 'Visible', 'off');
    hold on; grid on; box on;
    all_visible_points = [];
    plot_handles = gobjects(0);
    legend_labels = {};

    reference_cells = data_struct.all_reference_fronts{data_s_idx};
    pf_star = reference_cells{target_run_idx, final_slot_idx};
    pf_star = filter_valid_front(pf_star);
    if ~isempty(pf_star)
        academic_red = [0.8, 0.1, 0.1];
        h_ref = plot(pf_star(:, 1), pf_star(:, 2), '-', ...
            'Color', academic_red, 'LineWidth', 1.5, ...
            'DisplayName', 'Reference $\mathrm{PF}^*$');
        scatter(pf_star(:, 1), pf_star(:, 2), 60, ...
            'Marker', 'o', 'MarkerEdgeColor', academic_red, ...
            'MarkerEdgeAlpha', 0.5, 'MarkerFaceColor', 'none', ...
            'LineWidth', 1.2, 'HandleVisibility', 'off');
        all_visible_points = [all_visible_points; pf_star]; %#ok<AGROW>
        plot_handles(end + 1) = h_ref; %#ok<SAGROW>
        legend_labels{end + 1} = 'Reference $\mathrm{PF}^*$'; %#ok<SAGROW>
    end

    all_fronts = data_struct.current_scenario_all_run_final_fronts;
    for algorithm_index = 1:numel(algonames_data)
        front = all_fronts{algorithm_index, final_slot_idx, target_run_idx};
        front = filter_valid_front(front);
        if isempty(front), continue; end

        [~, sort_index] = sort(front(:, 1));
        front = front(sort_index, :);
        all_visible_points = [all_visible_points; front]; %#ok<AGROW>

        h_algorithm = plot(front(:, 1), front(:, 2), '--o', ...
            'Color', colors(algorithm_index, :), 'LineWidth', 1.2, ...
            'MarkerSize', 5, 'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', colors(algorithm_index, :), ...
            'DisplayName', algonames_legend{algorithm_index});
        plot_handles(end + 1) = h_algorithm; %#ok<SAGROW>
        legend_labels{end + 1} = algonames_legend{algorithm_index}; %#ok<SAGROW>

        knee_point = find_knee_point(front);
        if ~isempty(knee_point)
            plot(knee_point(1), knee_point(2), 'p', ...
                'MarkerSize', 10, 'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', colors(algorithm_index, :), ...
                'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
    end

    if isempty(all_visible_points)
        close(fig);
        warning('plotS3:NoValidPoints', ...
            'S%d的选定轮次没有有效前沿，未导出。', scenario_id);
        continue;
    end

    x_min = min(all_visible_points(:, 1));
    x_max = max(all_visible_points(:, 1));
    y_min = min(all_visible_points(:, 2));
    y_max = max(all_visible_points(:, 2));
    dx = max((x_max - x_min) * 0.08, max(abs([x_min, x_max])) * 0.01);
    dy = max((y_max - y_min) * 0.08, max(abs([y_min, y_max])) * 0.01);
    dx = max(dx, 1e-9);
    dy = max(dy, 1e-9);
    xlim([x_min - dx, x_max + dx]);
    ylim([y_min - dy, y_max + dy]);

    set(gca, 'TickLabelInterpreter', 'tex', 'FontName', 'Times New Roman', ...
        'Box', 'on', 'LineWidth', 1.1, 'FontSize', font_size);
    % [绘图修改-01] 纯数字刻度采用TeX，避免单独数字8被LaTeX显示为∞状字形。
    xlabel('$\mathrm{G}_1$ (Latency / s)', ...
        'Interpreter', 'latex', 'FontSize', font_size);
    ylabel('$\mathrm{G}_2$ (Energy / J)', ...
        'Interpreter', 'latex', 'FontSize', font_size);
    if isempty(current_label)
        plot_title = sprintf('Pareto Frontiers Comparison (S%d)', scenario_id);
    else
        plot_title = sprintf('%s Pareto Frontiers Comparison (S%d)', ...
            current_label, scenario_id);
    end
    title(plot_title, 'Interpreter', 'latex', 'FontSize', font_size + 1);

    % 多子图组合时在主文首图S1和补充材料首图S2保留完整图例。
    if (scenario_id == 1 || scenario_id == 2) && ~isempty(plot_handles)
        legend_handle = legend(plot_handles, legend_labels, ...
            'Interpreter', 'latex', 'FontSize', font_size - 4, ...
            'Location', 'northeast');
        set(legend_handle, 'Box', 'on', ...
            'EdgeColor', [0.8, 0.8, 0.8], ...
            'Color', [1, 1, 1, 0.8], 'ItemTokenSize', [15, 6]);
    end

    save_name = sprintf('PF_Result_S%d.pdf', scenario_id);
    full_save_path = fullfile(save_folder, save_name);
    exportgraphics(fig, full_save_path, 'ContentType', 'vector');
    if scenario_id == 2 || scenario_id == 4
        copyfile(full_save_path, fullfile(supp_folder, save_name));
    end
    fprintf('  已导出：%s\n\n', full_save_path);
    close(fig);
end

fprintf('S1--S8 Pareto前沿批量导出完成。\n');

%% 辅助函数
function front = filter_valid_front(front)
    if isempty(front), return; end
    valid = ~any(~isfinite(front) | front >= 1e9, 2);
    front = front(valid, :);
end

function knee_point = find_knee_point(front)
    if isempty(front) || size(front, 1) < 3
        knee_point = [];
        return;
    end
    front_min = min(front, [], 1);
    front_max = max(front, [], 1);
    front_range = front_max - front_min;
    front_range(front_range == 0) = 1e-6;
    normalized_front = (front - front_min) ./ front_range;
    [~, endpoint_1] = min(normalized_front(:, 1));
    [~, endpoint_2] = min(normalized_front(:, 2));
    point_1 = normalized_front(endpoint_1, :);
    point_2 = normalized_front(endpoint_2, :);
    direction = point_2 - point_1;
    distance = abs( ...
        direction(1) * (normalized_front(:, 2) - point_1(2)) - ...
        direction(2) * (normalized_front(:, 1) - point_1(1))) / ...
        max(norm(direction), 1e-6);
    [~, knee_index] = max(distance);
    knee_point = front(knee_index, :);
end
