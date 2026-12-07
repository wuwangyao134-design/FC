clc; clear; close all;

%% --- 步骤 0: 全局环境与 LaTeX 引擎设置 ---
set(0, 'DefaultTextInterpreter', 'latex');
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');

% 基础路径配置
base_folder = "E:\guthub-matlab\第二篇论文代码\leachkmeans-master\Compare_nsga_slot\R2_Calibrated_Results\20261202_060032"; 
file_name = "Experiment_Statistical_Results_S6_I80_M4_R2200x200_Slot10_20261202_073045.mat"; 
full_path = fullfile(base_folder, file_name);

save_folder = "D:\mat\IEEE Internet\ITOJ -Major";
if ~exist(save_folder, 'dir'), mkdir(save_folder); end

% 算法配置
alg_legend = {'Ours', 'NSGA-II', 'MOEA/D', 'INSGA-II', 'NSGA-III', 'MODDPG'};
alg_fields = {'MyNSGA_II', 'NSGA_II', 'MOEA_D', 'INSGA_II', 'NSGA_III', 'DRL_Baseline'};
metrics = {'IGD', 'HV', 'Spacing'}; 
sub_labels = {'(a)', '(b)', '(c)'};
s_idx = 6; % 锁定 S6 场景
target_slot = 10; % 锁定最后一个时间槽

% =========================================================================
% 🎨 学术配色方案
% =========================================================================
colors = [
    0.70, 0.10, 0.55; % 紫红色 (Ours)
    0.00, 0.40, 0.80; % 蓝色 (NSGA-II)
    0.00, 0.80, 0.10; % 绿色 (MOEA/D)
    0.00, 0.55, 0.55; % 孔雀蓝/深青色 (INSGA-II)
    1.00, 0.00, 1.00; % 紫色 (NSGA-III)
    0.60, 0.20, 0.20; % 棕红色 (MODDPG)
];
fontSize = 11; 

% 🌟 核心对齐参数：强制锁定所有图的内部主坐标轴位置与比例！
unified_main_axes_pos = [0.12, 0.15, 0.83, 0.75]; 

%% --- 步骤 1: 数据提取 ---
if ~isfile(full_path)
    error('⚠️ 未找到文件：%s', full_path);
end
data_struct = load(full_path);

%% --- 步骤 2: 指标循环绘图 ---
for m = 1:length(metrics)
    curr_metric = metrics{m};
    
    % 🌟 画布尺寸：固定单栏观感
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [2 2 4.5 3.5], 'Visible', 'off'); 
    
    % =====================================================================
    % 🌟 1. 绘制主图 (强制统一框线尺寸)
    % =====================================================================
    ax_main = axes('Position', unified_main_axes_pos); 
    hold(ax_main, 'on'); grid(ax_main, 'on'); box(ax_main, 'on');
    set(ax_main, 'GridLineStyle', '-', 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5);
    
    boxplot_data = [];
    group_idx = [];
    
    for a = 1:length(alg_fields)
        alg_name = alg_fields{a};
        if isfield(data_struct.all_scenario_results, alg_name)
            metric_cell = data_struct.all_scenario_results.(alg_name).(curr_metric);
            if length(metric_cell) >= s_idx && ~isempty(metric_cell{s_idx})
                run_data = metric_cell{s_idx}(:, target_slot);
            else
                run_data = metric_cell{1}(:, target_slot);
            end
            run_data(isnan(run_data)) = []; 
            
            % 🚨 兜底防爆设置 (配合画中画的 -10，这里设为 1e-11)
            if strcmp(curr_metric, 'IGD') || strcmp(curr_metric, 'Spacing')
                run_data(run_data <= 0) = 1e-11; 
            end
            
            % 🚨【重要修正】：Spacing 专属底层 log10 转换恢复！
            if strcmp(curr_metric, 'Spacing')
                run_data = log10(run_data);
            end
            
            boxplot_data = [boxplot_data; run_data];
            group_idx = [group_idx; repmat(a, length(run_data), 1)];
        end
    end
    
    if isempty(boxplot_data), close(fig); continue; end
    
    % 主图 Boxplot
    boxplot(ax_main, boxplot_data, group_idx, 'Notch', 'on', 'Symbol', 'r+', 'Widths', 0.5, 'Labels', alg_legend);
    
    % 主图颜色填充
    h_main = findobj(ax_main, 'Tag', 'Box');
    num_boxes = length(h_main);
    for j = 1:num_boxes
        alg_idx = num_boxes - j + 1;
        patch(get(h_main(j), 'XData'), get(h_main(j), 'YData'), colors(alg_idx, :), ...
            'FaceAlpha', 0.45, 'EdgeColor', colors(alg_idx, :), 'LineWidth', 1.2, 'Parent', ax_main);
    end
    
    % 主图标题美化
    title_str = sprintf('%s %s Boxplot (S%d)', sub_labels{m}, curr_metric, s_idx);
    title(ax_main, title_str, 'Interpreter', 'latex', 'FontSize', fontSize + 1);
    set(ax_main, 'TickLabelInterpreter', 'latex', 'FontSize', fontSize, 'LineWidth', 1.1, 'TickDir', 'in');
    xtickangle(ax_main, 25); 
    
    % [Plot modification 01 | 2026-09-24]
    % 原因：保留 IGD 的现有显示，仅使 HV 和 Spacing 根据实际数据范围自适应，
    % 并在上下界增加 10% 留白，避免离群点贴边或无效大面积空白。
    if strcmp(curr_metric, 'Spacing')
        ylabel(ax_main, sprintf('$\\log_{10}(\\mathrm{%s})$ at $t=%d$', curr_metric, target_slot), 'Interpreter', 'latex', 'FontSize', fontSize);
    else
        ylabel(ax_main, sprintf('$\\mathrm{%s}$ at $t=%d$', curr_metric, target_slot), 'Interpreter', 'latex', 'FontSize', fontSize);
    end

    if strcmp(curr_metric, 'IGD') || strcmp(curr_metric, 'HV') || strcmp(curr_metric, 'Spacing')
        finite_data = boxplot_data(isfinite(boxplot_data));
        if ~isempty(finite_data)
            data_min = min(finite_data);
            data_max = max(finite_data);
            data_span = data_max - data_min;

            if data_span <= eps(max(abs([data_min, data_max, 1])))
                data_span = max(abs(data_min), 1) * 0.1;
            end

            y_padding = 0.10 * data_span;
            y_lower = data_min - y_padding;
            y_upper = data_max + y_padding;

            % HV 为非负指标，自适应下界不延伸到负数。
            if strcmp(curr_metric, 'IGD') || strcmp(curr_metric, 'HV')
                y_lower = max(0, y_lower);
            end

            ylim(ax_main, [y_lower, y_upper]);
            yticks(ax_main, 'auto');
        end
    end

    % =====================================================================
    % [Plot modification 03 | 2026-09-25]
    % 原因：IGD 局部放大图改为对比 Ours、NSGA-II 和 NSGA-III，
    % 便于观察主图低 IGD 区域内的分布差异。
    % =====================================================================
    if false && strcmp(curr_metric, 'IGD') % 2026-12-06: 新数据分布均匀，移除小框
        
        % 📐 定位左上方
        inset_pos = [0.18, 0.49, 0.35, 0.32]; 
        ax_inset = axes('Position', inset_pos);
        hold(ax_inset, 'on'); grid(ax_inset, 'on'); box(ax_inset, 'on');
        
        % 提取 Ours(1)、NSGA-II(2) 和 NSGA-III(5)
        selected_algs = [1, 2, 5];
        inset_mask = ismember(group_idx, selected_algs);
        
        % [Plot modification 05 | 2026-09-25]
        % 原因：Ours 含有多个 IGD=0，直接 log10 需将零值压到 1e-11，
        % 会把嵌入图纵轴人为拉长至 -11。采用带明确标注的 log10(IGD+1e-4)，
        % 其中 1e-4 略低于本数据的最小正 IGD (1.31e-4)。
        igd_log_epsilon = 1e-4;
        inset_boxplot_data = log10(boxplot_data(inset_mask) + igd_log_epsilon);
        inset_group_idx = group_idx(inset_mask);
        
        % 绘制画中画的 Boxplot
        boxplot(ax_inset, inset_boxplot_data, inset_group_idx, 'Notch', 'off', 'Symbol', 'r+', ...
            'Widths', 0.5, 'Labels', alg_legend(selected_algs));
        
        % 画中画颜色填充
        h_inset = findobj(ax_inset, 'Tag', 'Box');
        num_inset_boxes = length(h_inset);
        for j = 1:num_inset_boxes
            alg_idx = selected_algs(num_inset_boxes - j + 1); 
            patch(get(h_inset(j), 'XData'), get(h_inset(j), 'YData'), colors(alg_idx, :), ...
                'FaceAlpha', 0.6, 'EdgeColor', colors(alg_idx, :), 'LineWidth', 1.0, 'Parent', ax_inset);
        end
        
        % 按变换后的实际数据自适应，并保留 7% 边距。
        igd_zoom_min = min(inset_boxplot_data);
        igd_zoom_max = max(inset_boxplot_data);
        igd_zoom_span = igd_zoom_max - igd_zoom_min;
        if igd_zoom_span <= eps(max(abs([igd_zoom_min, igd_zoom_max, 1])))
            igd_zoom_span = max(abs(igd_zoom_min), 1) * 0.1;
        end
        igd_zoom_padding = 0.07 * igd_zoom_span;
        ylim(ax_inset, ...
            [igd_zoom_min - igd_zoom_padding, ...
             igd_zoom_max + igd_zoom_padding]);
        yticks(ax_inset, 'auto');
        
        % 画中画网格线与格式美化
        set(ax_inset, 'GridLineStyle', '-', 'GridColor', [0.7 0.7 0.7]);
        set(ax_inset, 'TickLabelInterpreter', 'latex', 'FontSize', 8, 'LineWidth', 0.8);
        title(ax_inset, '$\log_{10}(\mathrm{IGD}+10^{-4})$', ...
            'Interpreter', 'latex', 'FontSize', 9);
    end

    % [Plot modification 02 | 2026-09-25]
    % 原因：HV 中 INSGA-II 的低值会拉大主图范围。主图保留全部数据，
    % 同时对其余五种方法的高 HV 区域增加自适应局部放大图，不隐藏离群点。
    if false && strcmp(curr_metric, 'HV') % 2026-12-06: 新数据无低值压缩，移除小框避免遮挡 MOEA/D
        selected_algs = [1, 2, 3, 5, 6];
        selected_labels = {'Ours', 'N-II', 'M/D', 'N-III', 'DRL'};
        inset_mask = ismember(group_idx, selected_algs);
        hv_inset_data = boxplot_data(inset_mask);
        hv_original_groups = group_idx(inset_mask);
        hv_inset_groups = zeros(size(hv_original_groups));

        for k = 1:numel(selected_algs)
            hv_inset_groups(hv_original_groups == selected_algs(k)) = k;
        end

        % [Plot modification 04 | 2026-09-25]
        % 原因：缩小并左移 HV 放大图，使其仅占用主图左下方无数据区域，
        % 避免遮挡 INSGA-II 的箱体和离群点。
        hv_inset_pos = [0.15, 0.25, 0.36, 0.28];
        ax_hv_inset = axes('Position', hv_inset_pos);
        hold(ax_hv_inset, 'on');
        grid(ax_hv_inset, 'on');
        box(ax_hv_inset, 'on');

        boxplot(ax_hv_inset, hv_inset_data, hv_inset_groups, ...
            'Notch', 'on', 'Symbol', 'r+', 'Widths', 0.48, ...
            'Labels', selected_labels);

        h_hv_inset = findobj(ax_hv_inset, 'Tag', 'Box');
        num_hv_inset_boxes = length(h_hv_inset);
        for j = 1:num_hv_inset_boxes
            alg_idx = selected_algs(num_hv_inset_boxes - j + 1);
            patch(get(h_hv_inset(j), 'XData'), get(h_hv_inset(j), 'YData'), ...
                colors(alg_idx, :), 'FaceAlpha', 0.60, ...
                'EdgeColor', colors(alg_idx, :), 'LineWidth', 0.9, ...
                'Parent', ax_hv_inset);
        end

        hv_zoom_min = min(hv_inset_data);
        hv_zoom_max = max(hv_inset_data);
        hv_zoom_span = hv_zoom_max - hv_zoom_min;
        if hv_zoom_span <= eps(max(abs([hv_zoom_min, hv_zoom_max, 1])))
            hv_zoom_span = max(abs(hv_zoom_min), 1) * 0.1;
        end
        hv_zoom_padding = 0.07 * hv_zoom_span;
        ylim(ax_hv_inset, ...
            [max(0, hv_zoom_min - hv_zoom_padding), ...
             hv_zoom_max + hv_zoom_padding]);
        yticks(ax_hv_inset, 'auto');
        xtickangle(ax_hv_inset, 24);
        set(ax_hv_inset, 'GridLineStyle', '-', ...
            'GridColor', [0.75 0.75 0.75], 'GridAlpha', 0.45, ...
            'TickLabelInterpreter', 'latex', 'FontSize', 5.8, ...
            'LineWidth', 0.8, 'TickDir', 'in');
        title(ax_hv_inset, 'High-HV region', ...
            'Interpreter', 'latex', 'FontSize', 7.5);
    end
    % =====================================================================
    
    % --- 步骤 4: 高保真纯矢量 PDF 导出 ---
    save_name_pdf = sprintf('Boxplot_%s_S%d.pdf', curr_metric, s_idx);
    full_save_path = fullfile(save_folder, save_name_pdf);
    
    exportgraphics(fig, full_save_path, 'ContentType', 'vector');
    fprintf('✅ 成功导出 PDF: %s\n', save_name_pdf);
    close(fig);
end
fprintf('🎉 绘图完毕！IGD 保留原设置，HV 与 Spacing 已按数据范围自适应。\n');
