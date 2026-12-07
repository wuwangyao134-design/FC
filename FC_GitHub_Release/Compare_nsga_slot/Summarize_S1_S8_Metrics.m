%% Summarize_S1_S8_Metrics
% 统计 S1--S8 第10时隙的 IGD、HV、FFR、Tmax、Nnds 和 Runtime。
% 输出：
%   1) S1_S8_Metric_Summary.csv      长表，可用于复核和二次制表；
%   2) S1_S8_Metric_Summary.mat      MATLAB汇总结构；
%   3) S1_S8_LaTeX_Table.tex         可直接复制的LaTeX表格。
%
% [统计修改-01 | 2026-09-24]
% 原因：汇总最终S1--S8的30次独立运行结果，以FFR替换Spacing，并正确
% 处理极端场景中空前沿导致的NaN。场景由I/M/区域尺寸识别，不依赖旧文件
% 中可能不准确的S编号。
%
% [统计修改-02 | 2026-09-24]
% 原因：正式数据已整理为S1.mat--S8.mat。优先按这八个明确文件读取，并
% 逐文件核验内部scenario_id及场景配置；若简洁文件不存在，再兼容原始长文件名。
%
% [统计修改-03 | 2026-09-24]
% 原因：按照论文原有tabularx模板输出表格，保持Ours/N-II/IN-II/N-III/
% M/D/MODDPG的列顺序，并以FFR替换Spacing。最优值依据表内显示精度自动加粗。

clc;

%% 1. 路径和基本设置
if ~exist('base_folder', 'var') || isempty(base_folder)
    % M4 writes each revised scenario into a timestamped subfolder here.
    base_folder = fullfile(fileparts(mfilename('fullpath')), 'R2_Calibrated_Results');
end
if ~exist('output_folder', 'var') || isempty(output_folder)
    output_folder = fullfile(base_folder, 'S1_S8_Metric_Summary');
end
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

evaluated_slot = 10;

% [Scenario ID, I, M, width, height]
scenario_catalog = [ ...
    1,  20,  2, 100, 100; ...
    2,  20,  2, 200, 200; ...
    3,  45,  3, 100, 100; ...
    4,  45,  3, 200, 200; ...
    5,  80,  4, 100, 100; ...
    6,  80,  4, 200, 200; ...
    7, 150,  8, 300, 300; ...
    8, 300, 15, 500, 500];

algorithm_fields = { ...
    'MyNSGA_II', 'NSGA_II', 'MOEA_D', ...
    'INSGA_II', 'NSGA_III', 'DRL_Baseline'};
algorithm_labels = { ...
    'HMD-NSGA-II', 'NSGA-II', 'MOEA/D', ...
    'INSGA-II', 'NSGA-III', 'MODDPG'};

%% 2. 收集候选文件，并按协议指纹筛选（2026-11-30）
% 结果目录混有不同代数/方法版本的试点；协议不一致的文件不能进同一张表。
cand_paths = strings(0,1);
cand_dates = zeros(0,1);
cand_scen  = zeros(0,1);
cand_proto = strings(0,1);

% 2.1 明确的 S1.mat--S8.mat（同名文件优先，仍受协议筛选）
for scenario_id = 1:8
    compact_path = fullfile(base_folder, sprintf('S%d.mat', scenario_id));
    if isfile(compact_path)
        cand_paths(end+1,1) = string(compact_path);
        cand_dates(end+1,1) = dir(compact_path).datenum + 1e6;
        cand_scen(end+1,1)  = scenario_id;
        cand_proto(end+1,1) = protocol_id_of(compact_path);
    end
end

% 2.2 原始长文件名结果
matched_files = dir(fullfile(base_folder, '**', ...
    'Experiment_Statistical_Results_*.mat'));
names = {matched_files.name};
keep = ~contains(names, '_NormalizedMetrics', 'IgnoreCase', true) & ...
       ~contains(names, 'RAW_CHECKPOINT', 'IgnoreCase', true);
matched_files = matched_files(keep);

for file_idx = 1:numel(matched_files)
    file_name = matched_files(file_idx).name;
    tokens = regexp(file_name, ...
        '_I(\d+)_M(\d+)_R2(\d+)x(\d+)_Slot', 'tokens', 'once');
    if isempty(tokens)
        continue;
    end
    config = str2double(tokens);
    catalog_row = find( ...
        scenario_catalog(:,2) == config(1) & ...
        scenario_catalog(:,3) == config(2) & ...
        scenario_catalog(:,4) == config(3) & ...
        scenario_catalog(:,5) == config(4), 1);
    if isempty(catalog_row)
        continue;
    end
    full_path = fullfile(matched_files(file_idx).folder, file_name);
    cand_paths(end+1,1) = string(full_path);
    cand_dates(end+1,1) = matched_files(file_idx).datenum;
    cand_scen(end+1,1)  = scenario_catalog(catalog_row,1);
    cand_proto(end+1,1) = protocol_id_of(full_path);
end

% 2.3 目标协议：环境变量优先；否则取最新一个带协议标记的文件
target_protocol = getenv('M4_PROTOCOL_ID');
if isempty(target_protocol)
    has_proto = cand_proto ~= "legacy";
    if any(has_proto)
        score = cand_dates;
        score(~has_proto) = -inf;
        [~, newest_idx] = max(score);
        target_protocol = char(cand_proto(newest_idx));
    else
        target_protocol = 'legacy';
    end
end
target_protocol = string(target_protocol);
fprintf('目标协议（target protocol）: %s\n', target_protocol);

% 2.4 每个场景只取该协议下最新的文件
selected_paths = strings(8,1);
selected_dates = -inf(8,1);
for k = 1:numel(cand_paths)
    if cand_proto(k) ~= target_protocol
        continue;
    end
    sid = cand_scen(k);
    if cand_dates(k) > selected_dates(sid)
        selected_dates(sid) = cand_dates(k);
        selected_paths(sid) = cand_paths(k);
    end
end

% 2.5 报告被排除的协议，避免"不同版本混表"
other = cand_proto(cand_proto ~= target_protocol);
if ~isempty(other)
    unique_other = unique(other);
    fprintf('已排除 %d 个非目标协议文件，涉及协议：%s\n', ...
        numel(other), strjoin(cellstr(unique_other), ', '));
end

missing_scenarios = find(strlength(selected_paths) == 0);
if ~isempty(missing_scenarios)
    error('Summary:MissingScenarios', ...
        '未找到目标协议 %s 下以下场景的结果文件：%s', ...
        target_protocol, mat2str(missing_scenarios'));
end

% An ID narrows candidate selection; compare the complete saved protocol
% before pooling scenarios. This catches fields omitted from an ID and
% prevents a rounded numeric field from silently mixing configurations.
if target_protocol ~= "legacy"
    reference_protocol = [];
    for sid = 1:8
        item = load(selected_paths(sid), 'protocol');
        if ~isfield(item, 'protocol') || ~isstruct(item.protocol) || ...
                ~isfield(item.protocol, 'id') || ...
                string(item.protocol.id) ~= target_protocol
            error('Summary:ProtocolMissing', ...
                'S%d result has no matching protocol: %s', sid, selected_paths(sid));
        end
        if isfield(item.protocol, 'scenario_id') && ...
                item.protocol.scenario_id ~= sid
            error('Summary:ProtocolScenarioMismatch', ...
                'S%d result contains protocol.scenario_id=%d: %s', ...
                sid, item.protocol.scenario_id, selected_paths(sid));
        end
        comparable = rmfield(item.protocol, ...
            intersect(fieldnames(item.protocol), {'id','scenario_id'}));
        if isempty(reference_protocol)
            reference_protocol = comparable;
        elseif ~isequaln(reference_protocol, comparable)
            error('Summary:ProtocolMismatch', ...
                'S%d full protocol differs from S1 despite matching IDs: %s', ...
                sid, selected_paths(sid));
        end
    end
else
    warning('Summary:LegacyProtocol', ...
        'Legacy result files have no verifiable complete protocol.');
end

fprintf('将使用以下结果文件：\n');
for scenario_id = 1:8
    fprintf('  S%d: %s\n', scenario_id, selected_paths(scenario_id));
end

%% 3. 逐场景、逐算法计算统计量
summary_rows = repmat(struct( ...
    'Scenario', '', 'Algorithm', '', ...
    'IGD_Mean', NaN, 'IGD_Std', NaN, 'IGD_ValidRuns', 0, ...
    'HV_Mean', NaN, 'HV_Std', NaN, 'HV_ValidRuns', 0, ...
    'FFR_Percent', NaN, 'SuccessfulRuns', 0, 'TotalRuns', 0, ...
    'DSR_Percent', NaN, 'DeadlineSuccessfulRuns', 0, ...
    'Tmax_Mean', NaN, 'Tmax_Std', NaN, 'Tmax_ValidRuns', 0, ...
    'Tmax_Basis', '', ...
    'Nnds_Mean', NaN, 'Nnds_Std', NaN, ...
    'Runtime_Mean', NaN, 'Runtime_Std', NaN, ...
    'SourceFile', ''), 8*numel(algorithm_fields), 1);

latex_values = cell(8, numel(algorithm_fields), 7);
metric_means = nan(8, numel(algorithm_fields), 7);
metric_stds = nan(8, numel(algorithm_fields), 7);
row_idx = 0;

fprintf('\n================ S1--S8 指标汇总（时隙 %d） ================\n', ...
    evaluated_slot);

for scenario_id = 1:8
    result_data = load(selected_paths(scenario_id), ...
        'all_scenario_results', 'nSlots', 'num_stat_runs', ...
        'experimental_scenarios', 'scenario_id');

    validate_result_identity(result_data, scenario_id, ...
        scenario_catalog(scenario_id,2:5), selected_paths(scenario_id));

    if evaluated_slot > result_data.nSlots
        error('Summary:InvalidSlot', ...
            'S%d仅包含%d个时隙，无法读取时隙%d。', ...
            scenario_id, result_data.nSlots, evaluated_slot);
    end

    % 当前正式文件通常只含一个场景，因此数据索引为1；兼容旧多场景文件。
    data_s_idx = resolve_scenario_index(result_data, scenario_catalog(scenario_id,2:5));

    fprintf('\nS%d (I=%d, M=%d, %dx%d m^2)\n', ...
        scenario_id, scenario_catalog(scenario_id,2), ...
        scenario_catalog(scenario_id,3), scenario_catalog(scenario_id,4), ...
        scenario_catalog(scenario_id,5));

    for algorithm_idx = 1:numel(algorithm_fields)
        row_idx = row_idx + 1;
        field_name = algorithm_fields{algorithm_idx};
        display_name = algorithm_labels{algorithm_idx};

        if ~isfield(result_data.all_scenario_results, field_name)
            error('Summary:MissingAlgorithm', ...
                'S%d结果中缺少算法字段%s。', scenario_id, field_name);
        end
        block = result_data.all_scenario_results.(field_name);

        igd = get_slot_vector(block.IGD{data_s_idx}, evaluated_slot);
        hv = get_slot_vector(block.HV{data_s_idx}, evaluated_slot);
        tmax = get_slot_vector(block.Tmax{data_s_idx}, evaluated_slot);
        nnds = get_slot_vector(block.NumFeasibleSolutions{data_s_idx}, evaluated_slot);
        runtime = get_slot_vector(block.Runtime{data_s_idx}, evaluated_slot);

        total_runs = numel(nnds);
        successful_mask = isfinite(nnds) & nnds > 0;
        successful_runs = sum(successful_mask);
        ffr = 100 * successful_runs / total_runs;

        [igd_mean, igd_std, igd_n] = finite_stats(igd);
        [hv_mean, hv_std, hv_n] = finite_stats(hv);
        has_front_tmax = isfield(block, 'TmaxDefinition') && ...
            strcmp(block.TmaxDefinition, 'feasible-front mean');
        has_selected_tmax = isfield(block, 'TmaxDefinition') && ...
            startsWith(block.TmaxDefinition, 'selected schedule execution makespan');
        if has_front_tmax
            assert(all(isfinite(tmax(successful_mask))), ...
                'Missing feasible-front Tmax in a successful run.');
            [tmax_mean, tmax_std, tmax_n] = finite_stats(tmax(successful_mask));
            tmax_basis = 'feasible-front mean';
        elseif has_selected_tmax
            % Selected Tmax exists only when the nominal full deadline is met.
            % FFR remains the fraction of runs with a feasible front.
            [tmax_mean, tmax_std, tmax_n] = finite_stats(tmax);
            tmax_basis = block.TmaxDefinition;
        else
            % Legacy files store population means, even on successful runs.
            tmax_mean = NaN;
            tmax_std = NaN;
            tmax_n = 0;
            tmax_basis = 'unverified legacy definition';
        end
        if has_selected_tmax
            dsr = 100 * tmax_n / total_runs;
        else
            dsr = NaN; % Old front-mean Tmax cannot establish deadline success.
        end
        [nnds_mean, nnds_std] = finite_stats(nnds);
        [runtime_mean, runtime_std] = finite_stats(runtime);

        summary_rows(row_idx).Scenario = sprintf('S%d', scenario_id);
        summary_rows(row_idx).Algorithm = display_name;
        summary_rows(row_idx).IGD_Mean = igd_mean;
        summary_rows(row_idx).IGD_Std = igd_std;
        summary_rows(row_idx).IGD_ValidRuns = igd_n;
        summary_rows(row_idx).HV_Mean = hv_mean;
        summary_rows(row_idx).HV_Std = hv_std;
        summary_rows(row_idx).HV_ValidRuns = hv_n;
        summary_rows(row_idx).FFR_Percent = ffr;
        summary_rows(row_idx).DSR_Percent = dsr;
        summary_rows(row_idx).DeadlineSuccessfulRuns = tmax_n;
        summary_rows(row_idx).SuccessfulRuns = successful_runs;
        summary_rows(row_idx).TotalRuns = total_runs;
        summary_rows(row_idx).Tmax_Mean = tmax_mean;
        summary_rows(row_idx).Tmax_Std = tmax_std;
        summary_rows(row_idx).Tmax_ValidRuns = tmax_n;
        summary_rows(row_idx).Tmax_Basis = tmax_basis;
        summary_rows(row_idx).Nnds_Mean = nnds_mean;
        summary_rows(row_idx).Nnds_Std = nnds_std;
        summary_rows(row_idx).Runtime_Mean = runtime_mean;
        summary_rows(row_idx).Runtime_Std = runtime_std;
        summary_rows(row_idx).SourceFile = char(selected_paths(scenario_id));

        latex_values{scenario_id,algorithm_idx,1} = format_pm(igd_mean,igd_std,4);
        latex_values{scenario_id,algorithm_idx,2} = format_pm(hv_mean,hv_std,4);
        latex_values{scenario_id,algorithm_idx,3} = sprintf('%.1f',ffr);
        latex_values{scenario_id,algorithm_idx,4} = sprintf('%.1f',dsr);
        latex_values{scenario_id,algorithm_idx,5} = format_pm(tmax_mean,tmax_std,4);
        if ~(has_front_tmax || has_selected_tmax) || tmax_n == 0
            latex_values{scenario_id,algorithm_idx,5} = 'N/A';
        end
        latex_values{scenario_id,algorithm_idx,6} = format_pm(nnds_mean,nnds_std,1);
        latex_values{scenario_id,algorithm_idx,7} = format_pm(runtime_mean,runtime_std,3);
        metric_means(scenario_id,algorithm_idx,:) = [ ...
            igd_mean, hv_mean, ffr, dsr, tmax_mean, nnds_mean, runtime_mean];
        metric_stds(scenario_id,algorithm_idx,:) = [ ...
            igd_std, hv_std, NaN, NaN, tmax_std, nnds_std, runtime_std];

        fprintf(['  %-12s IGD=%-20s HV=%-20s FFR=%5.1f%% (%d/%d) ' ...
                 'DSR=%5.1f%% Tmax=%-20s Nnds=%-16s Runtime=%s s\n'], ...
            display_name, latex_values{scenario_id,algorithm_idx,1}, ...
            latex_values{scenario_id,algorithm_idx,2}, ffr, ...
            successful_runs,total_runs, dsr, ...
            latex_values{scenario_id,algorithm_idx,5}, ...
            latex_values{scenario_id,algorithm_idx,6}, ...
            latex_values{scenario_id,algorithm_idx,7});
    end
end

%% 4. 保存CSV和MAT汇总
summary_table = struct2table(summary_rows);
csv_path = fullfile(output_folder, 'S1_S8_Metric_Summary.csv');
mat_path = fullfile(output_folder, 'S1_S8_Metric_Summary.mat');
writetable(summary_table, csv_path);
save(mat_path, 'summary_table', 'selected_paths', 'scenario_catalog', ...
    'algorithm_fields', 'algorithm_labels', 'evaluated_slot', 'target_protocol');

%% 5. 生成可直接复制的LaTeX表格
tex_path = fullfile(output_folder, 'S1_S8_LaTeX_Table.tex');
fid = fopen(tex_path, 'w', 'n', 'UTF-8');
if fid < 0
    error('Summary:CannotWriteTex', '无法创建LaTeX文件：%s', tex_path);
end
fprintf(fid, '%% Automatically generated by Summarize_S1_S8_Metrics.m\n');
fprintf(fid, '\\begin{table*}[!t]\n');
fprintf(fid, '\t\\centering\n');
fprintf(fid, ['\t\\caption{Comprehensive Benchmark Results Across All ' ...
    'Experimental Scenarios (S1 to S8). Except for FFR and DSR, results are ' ...
    'presented as $\\text{Mean} \\pm \\text{Std}$ with condensed ' ...
    'precision for visual clarity; FFR and DSR are percentages. ' ...
    'For revised results, $T_{\\max}$ is the execution makespan of the ' ...
    'selected schedule, averaged over runs meeting the full 5-s deadline ' ...
    'with 0.10-s control overhead. DSR is the fraction of all runs meeting ' ...
    'that full deadline; the corresponding counts are in the CSV. ' ...
    'FFR counts runs with a feasible non-dominated front, irrespective of ' ...
    'full deadline compliance. $N_{\\mathrm{nds}}$ counts distinct feasible ' ...
    'non-dominated objective points. N/A for $T_{\\max}$ can mean no feasible ' ...
    'front or no deadline-met run; FFR and DSR distinguish these cases. ' ...
    'The best results are bolded except conditional $T_{\\max}$ means. ' ...
    '(N-II: NSGA-II, IN-II: INSGA-II, N-III: NSGA-III, ' ...
    'M/D: MOEA/D).}\n']);
fprintf(fid, '\t\\label{tab:comprehensive_global_benchmark}\n');
fprintf(fid, '\t\\renewcommand{\\arraystretch}{1.2}\n');
fprintf(fid, '\t\\setlength{\\tabcolsep}{5pt}\n');
fprintf(fid, ['\t\\begin{tabularx}{\\textwidth}' ...
    '{@{} l l *{6}{>{\\centering\\arraybackslash}X} @{}}\n']);
fprintf(fid, '\t\t\\toprule\n');
fprintf(fid, ['\t\t\\textbf{Scenario} & \\textbf{Metric} & ' ...
    '\\textbf{Ours} & \\textbf{N-II} & \\textbf{IN-II} & ' ...
    '\\textbf{N-III} & \\textbf{M/D} & \\textbf{MODDPG} \\\\\n']);
fprintf(fid, '\t\t\\midrule\n');

% 以下内容通过fprintf的%s参数写入，因此每个LaTeX命令仅保留一个反斜杠。
metric_tex = {'$\mathrm{IGD} \downarrow$', ...
    '$\mathrm{HV} \uparrow$', ...
    '$\mathrm{FFR}\,(\%) \uparrow$', ...
    '$\mathrm{DSR}\,(\%) \uparrow$', ...
    '$T_{\max}\,\mathrm{(s)} \downarrow$', ...
    '$N_{\mathrm{nds}} \uparrow$', ...
    '$\mathrm{Runtime}\,\mathrm{(s)} \downarrow$'};
% 与原论文模板一致：均值保留较高精度，标准差采用压缩精度以保留列间留白。
mean_digits = [4, 4, 1, 1, 4, 1, 3];
std_digits = [2, 2, 0, 0, 2, 1, 2];
larger_is_better = [false, true, true, true, false, true, false];
% 内部保存顺序为HMD, NSGA-II, MOEA/D, INSGA-II, NSGA-III, MODDPG；
% 论文模板顺序为Ours, N-II, IN-II, N-III, M/D, MODDPG。
latex_order = [1, 2, 4, 5, 3, 6];

for scenario_id = 1:8
    fprintf(fid, '\t\t%% --- SCENARIO S%d ---\n', scenario_id);
    for metric_idx = 1:numel(metric_tex)
        displayed_means = round( ...
            squeeze(metric_means(scenario_id,:,metric_idx)), ...
            mean_digits(metric_idx));
        finite_mask = isfinite(displayed_means);
        if larger_is_better(metric_idx)
            best_value = max(displayed_means(finite_mask));
        else
            best_value = min(displayed_means(finite_mask));
        end

        if metric_idx == 1
            fprintf(fid, '\t\t\\multirow{7}{*}{\\textbf{S%d}}', scenario_id);
        else
            fprintf(fid, '\t\t');
        end
        fprintf(fid, ' & %s', metric_tex{metric_idx});
        for column_idx = 1:numel(latex_order)
            algorithm_idx = latex_order(column_idx);
            mu = metric_means(scenario_id,algorithm_idx,metric_idx);
            sigma = metric_stds(scenario_id,algorithm_idx,metric_idx);
            is_best = metric_idx ~= 5 && isfinite(mu) && ...
                round(mu,mean_digits(metric_idx)) == best_value;
            cell_text = format_latex_cell(mu, sigma, ...
                mean_digits(metric_idx), std_digits(metric_idx), ...
                is_best, metric_idx == 3 || metric_idx == 4);
            if metric_idx == 5 && strcmp(latex_values{scenario_id,algorithm_idx,5}, 'N/A')
                cell_text = 'N/A';
            end
            fprintf(fid, ' & %s', cell_text);
        end
        fprintf(fid, ' \\\\\n');
    end
    if scenario_id < 8
        fprintf(fid, '\t\t\\cmidrule(lr){1-8}\n\n');
    end
end

fprintf(fid, '\t\t\\bottomrule\n');
fprintf(fid, '\t\\end{tabularx}\n');
fprintf(fid, '\\end{table*}\n\n');
fprintf(fid, ['%% Note: A dash (--) indicates that the corresponding metric ' ...
    'could not be computed because no valid front was obtained.\n']);
fclose(fid);

fprintf('\n汇总完成：\n');
fprintf('  CSV:   %s\n', csv_path);
fprintf('  MAT:   %s\n', mat_path);
fprintf('  LaTeX: %s\n', tex_path);

%% Local functions
function data_s_idx = resolve_scenario_index(result_data, target_config)
    data_s_idx = 1;
    if ~isfield(result_data, 'experimental_scenarios') || ...
            numel(result_data.experimental_scenarios) <= 1
        return;
    end
    for idx = 1:numel(result_data.experimental_scenarios)
        cfg = result_data.experimental_scenarios{idx};
        if iscell(cfg)
            cfg = cell2mat(cfg);
        end
        if numel(cfg) >= 4 && isequal(double(cfg(1:4)), double(target_config))
            data_s_idx = idx;
            return;
        end
    end
end

function validate_result_identity(result_data, expected_id, expected_config, file_path)
    if isfield(result_data, 'scenario_id') && ...
            ~isequal(double(result_data.scenario_id), double(expected_id))
        error('Summary:ScenarioIdMismatch', ...
            '%s内部scenario_id=%g，但文件被指定为S%d。', ...
            file_path, double(result_data.scenario_id), expected_id);
    end

    if isfield(result_data, 'experimental_scenarios') && ...
            numel(result_data.experimental_scenarios) == 1
        actual_config = flatten_numeric_config( ...
            result_data.experimental_scenarios{1});
        if numel(actual_config) < 4 || ...
                ~isequal(actual_config(1:4), double(expected_config))
            error('Summary:ScenarioConfigMismatch', ...
                '%s内部场景配置%s与S%d预期配置%s不一致。', ...
                file_path, mat2str(actual_config), expected_id, ...
                mat2str(expected_config));
        end
    end
end

function values = flatten_numeric_config(config)
    while iscell(config) && isscalar(config)
        config = config{1};
    end
    if iscell(config)
        values = cellfun(@double, config);
    else
        values = double(config);
    end
    values = values(:)';
end

function x = get_slot_vector(matrix, slot_idx)
    if size(matrix,2) < slot_idx
        error('Summary:MetricSlotMissing', ...
            '指标矩阵仅有%d个时隙，无法读取时隙%d。',size(matrix,2),slot_idx);
    end
    x = matrix(:,slot_idx);
end

function [mu,sigma,n] = finite_stats(x)
    x = x(isfinite(x));
    n = numel(x);
    if isempty(x)
        mu = NaN;
        sigma = NaN;
    else
        mu = mean(x);
        sigma = std(x);
    end
end

function text = format_pm(mu,sigma,digits)
    if ~isfinite(mu) || ~isfinite(sigma)
        text = '--';
        return;
    end
    % 避免sprintf将LaTeX命令\pm误解析为MATLAB转义序列。
    number_format = sprintf('%%.%df',digits);
    text = [sprintf(number_format,mu), ' $\pm$ ', ...
        sprintf(number_format,sigma)];
end

function text = format_latex_cell(mu,sigma,mean_digits,std_digits,is_best,is_ffr)
    if ~isfinite(mu)
        text = '$\mathrm{--}$';
        return;
    end
    mean_format = sprintf('%%.%df',mean_digits);
    mean_text = sprintf(mean_format,mu);
    if is_ffr
        if is_best
            mean_text = ['\mathbf{', mean_text, '}'];
        end
        text = ['$', mean_text, '$'];
    else
        std_format = sprintf('%%.%df',std_digits);
        std_text = sprintf(std_format,sigma);
        if is_best
            % 整个最优单元格加粗，使均值、正负号和标准差均清晰突出。
            text = ['$\mathbf{', mean_text, '}\,\boldsymbol{\pm}\,', ...
                '\mathbf{', std_text, '}$'];
        else
            text = ['$', mean_text, '\,\pm\,', std_text, '$'];
        end
    end
end

function id = protocol_id_of(path)
% Read only the protocol struct; files without it are treated as legacy.
    id = "legacy";
    try
        S = load(path, 'protocol');
        if isfield(S, 'protocol') && isfield(S.protocol, 'id') && ...
                ~isempty(S.protocol.id)
            id = string(S.protocol.id);
        end
    catch
        % Unreadable/partial files are filtered as legacy.
    end
end
