% =========================================================================
% NSGA-II、MyNSGA-II、MOPO、INSGA-II、NSGA-III 主执行脚本 (main_compare.m)
% 描述: 对比原始 NSGA-II、带有记忆机制及自适应参数的 MyNSGA-II、
%       MOPO (2026)、INSGA-II (2022) 和 NSGA-III。
% =========================================================================
clc;
clear;
close all;

%% 0. 全局参数设定
nSlots = 10; 
num_stat_runs = 30; % 建议在正式跑数据时改为 30

% --- 场景目录：[ID, I, M, width, height] ---
scenario_catalog = {
    1,  20,  2, 100, 100;
    2,  20,  2, 200, 200;
    3,  45,  3, 100, 100;
    4,  45,  3, 200, 200;
    5,  80,  4, 100, 100;
    6,  80,  4, 200, 200;
    7, 150,  8, 300, 300;
    8, 300, 15, 500, 500
};

% 正式实验时只需修改这一行，取值范围为 1--8。
scenario_id = 5;

% 可选环境变量覆盖：便于分场景运行与快速试点。
if ~isempty(getenv('M4_SCENARIO'))
    scenario_id = str2double(getenv('M4_SCENARIO'));
end
if ~isempty(getenv('M4_RUNS'))
    num_stat_runs = str2double(getenv('M4_RUNS'));
end
if ~isempty(getenv('M4_SLOTS'))
    nSlots = str2double(getenv('M4_SLOTS'));
end

catalog_ids = cell2mat(scenario_catalog(:, 1));
catalog_row = find(catalog_ids == scenario_id, 1);
if isempty(catalog_row)
    error('M4:InvalidScenarioID', 'scenario_id 必须是 1--8 之间的整数。');
end
experimental_scenarios = cell(1, 1);
experimental_scenarios{1} = scenario_catalog(catalog_row, 2:5);
num_scenarios = 1;

% --- 更新算法名称列表 ---
alg_names_for_results = {'MyNSGA_II', 'NSGA_II', 'MOEA_D', 'INSGA_II', 'NSGA_III','DRL_Baseline'};
metric_names = {'IGD', 'HV', 'Spacing', 'Spread', 'Runtime', ...
    'SolverRuntime', 'NumFeasibleSolutions', 'Tmax', 'FrontMeanTmax'};

control_seconds = [0 0.05 0.10 0.25]; % Assumed dispatch/apply durations (s).
nominal_control_seconds = 0.10; % Main table; all four assumptions remain in slot_decisions.
nominal_control_index = find(abs(control_seconds-nominal_control_seconds) < 1e-12, 1);
assert(~isempty(nominal_control_index), 'Nominal control duration is missing.');
slot_decisions = struct();
all_scenario_results = struct();
for a_name = alg_names_for_results
    slot_decisions.(a_name{1}) = cell(num_scenarios, num_stat_runs, nSlots);
    all_scenario_results.(a_name{1}).RuntimeDefinition = ...
        'release-to-schedule-selection time, excluding assumed control and execution';
    all_scenario_results.(a_name{1}).TmaxDefinition = ...
        'selected schedule execution makespan at nominal control duration; NaN if deadline missed';
    for m_name = metric_names
        all_scenario_results.(a_name{1}).(m_name{1}) = cell(num_scenarios, 1);
        for s = 1:num_scenarios
            all_scenario_results.(a_name{1}).(m_name{1}){s} = zeros(num_stat_runs, nSlots);
        end
    end
end

% 输出文件夹配置
output_base_folder = fileparts(mfilename('fullpath'));
output_main_folder = fullfile(output_base_folder, 'R2_Calibrated_Results');
output_timestamp_folder = fullfile(output_main_folder, string(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
if ~exist(output_timestamp_folder, 'dir'), mkdir(output_timestamp_folder); end
% Persist console progress during long runs, including the last completed
% slot if the batch process is interrupted before the final MAT save.
diary(fullfile(output_timestamp_folder, 'progress.log'));
diary on;
fprintf('M4 started: S%d, %d independent runs, %d slots per run.\n', ...
    scenario_id, num_stat_runs, nSlots);

% [新增] 创建一个全局变量，用于存储所有场景的专属参考前沿，供最后画图使用
all_reference_fronts = cell(num_scenarios, 1);

% 指标统一在归一化目标空间中计算。每个场景、每个时隙使用
% 全部算法和全部独立运行共享的 ideal/worst 边界。
all_normalized_reference_fronts = cell(num_scenarios, 1);
all_metric_normalization_bounds = cell(num_scenarios, 1);

% [新增] 专门用来存放每次运行的“被剪枝的精确解”，留着给审稿人看画图用
all_pruned_exact_pfs = cell(num_stat_runs, 1);

% 保存每个场景、每次独立运行的 REMODDPG 训练诊断信息。
all_REMODDP_training_info = cell(num_scenarios, num_stat_runs);
trained_in_slot = false(num_scenarios, num_stat_runs, nSlots);

%% 5. 场景循环
channel_seeds = zeros(num_scenarios,num_stat_runs,nSlots);
problem_base.objFunc = @EvaluateParticle;
problem_base.Tslot = 5;
problem_base.systemTotalBandwidth = 225e6;
problem_base.nObj = 2;
% 2026-12-01: objective-constraint alignment experiment.
%   M4_DELAY_OBJ=mean (default) : first objective = mean completion delay
%   M4_DELAY_OBJ=tmax          : first objective = maximum completion time
delay_obj = lower(getenv('M4_DELAY_OBJ'));
if isempty(delay_obj)
    delay_obj = 'mean';
end
assert(any(strcmp(delay_obj, {'mean','tmax'})), ...
    'M4_DELAY_OBJ must be mean or tmax.');
problem_base.delayObjective = delay_obj;
% 2026-12-01: preference-aware deployment experiment.
%   M4_LAMBDA=0 (default): deadline-feasible minimum-energy schedule
%   M4_LAMBDA in (0,1]  : deadline-feasible schedule minimizing
%                         lambda*normalized(mean delay) + (1-lambda)*normalized(energy)
lambda_obj = str2double(getenv('M4_LAMBDA'));
if isnan(lambda_obj)
    lambda_obj = 0;
end
assert(lambda_obj >= 0 && lambda_obj <= 1, 'M4_LAMBDA must be in [0,1].');

for s_idx = 1:num_scenarios
    % 1. 从列表中提取当前场景的配置参数
    current_scenario_config = experimental_scenarios{s_idx};
    % 2. 用场景编号设定种子，确保物理终端位置固定
    rng(scenario_id * 100); 
    problem = CreateFogProblem(current_scenario_config, problem_base); 
    
    % --- [核心：基础参数] ---
    % 2026-11-30: decouple offline planning from the online runtime budget.
    % Planning is design-time and not bound by the 5-s slot; runtime is.
    %   M4_GENS      : runtime generations per slot (default 75)
    %   M4_PLAN_GENS : offline planning generations  (default 200)
    runtime_gens = 75;
    planning_gens = 200;
    if ~isempty(getenv('M4_GENS'))
        gens_override = str2double(getenv('M4_GENS'));
        assert(isfinite(gens_override) && gens_override >= 1, ...
            'M4_GENS must be a positive integer.');
        runtime_gens = round(gens_override);
    end
    if ~isempty(getenv('M4_PLAN_GENS'))
        plan_override = str2double(getenv('M4_PLAN_GENS'));
        assert(isfinite(plan_override) && plan_override >= 1, ...
            'M4_PLAN_GENS must be a positive integer.');
        planning_gens = round(plan_override);
    end
    fprintf('Runtime generations/slot: %d; planning generations: %d\n', ...
        runtime_gens, planning_gens);
    base_params = struct('N', 100, 'T_max', runtime_gens, 'pc', 0.9, 'pm', 0.05, 'mu', 20, 'mum', 20, ...
                         'pm_cont_coeff', 0.8, 'pm_disc_coeff', 1.2, ...
                         'mum_cont_coeff', 1.1, 'mum_disc_coeff', 0.9);

    params_my_nsga = base_params; 
    params_my_nsga.adaptive_enabled = true; 
    params_my_nsga.hybrid_enabled   = true; 
    params_my_nsga.memory_ratio     = 0.1;
    % 2026-11-30: main method uses the Eq. (8) differential step.
    % M4_EQ8=0 disables it; M4_HMD_MEMORY overrides memory_ratio.
    params_my_nsga.eq8_enabled = true;
    if ~isempty(getenv('M4_EQ8'))
        params_my_nsga.eq8_enabled = str2double(getenv('M4_EQ8')) ~= 0;
    end
    if ~isempty(getenv('M4_HMD_MEMORY'))
        params_my_nsga.memory_ratio = str2double(getenv('M4_HMD_MEMORY'));
    end
    % 2026-12-01: dual-archive pilot. M4_SAFETY=1 transfers a low-Tmax
    % feasible safety set together with the performance front.
    safety_on = ~isempty(getenv('M4_SAFETY')) && str2double(getenv('M4_SAFETY')) ~= 0;
    safety_k = 20;
    if ~isempty(getenv('M4_SAFETY_K'))
        safety_k = round(str2double(getenv('M4_SAFETY_K')));
        assert(isfinite(safety_k) && safety_k >= 1, ...
            'M4_SAFETY_K must be a positive integer.');
    end
    params_my_nsga.safety_enabled = safety_on;
    params_my_nsga.safety_size = safety_k;
    params_my_nsga.pm_min = 0.01;
    params_my_nsga.pm_max = 0.1;
    params_my_nsga.mum_min = 5; 
    params_my_nsga.mum_max = 20;
        
    params_nsga = base_params;
    % 2026-11-30: warm-start baseline for the R1-4 comparison.
    % M4_NSGA_MEMORY=0 runs the cold-start ablation.
    params_nsga.memory_ratio = 0.1;
    if ~isempty(getenv('M4_NSGA_MEMORY'))
        params_nsga.memory_ratio = str2double(getenv('M4_NSGA_MEMORY'));
    end

    params_moead = base_params;
    params_moead.T = 20;             
    params_moead.delta = 0.9;        
    
    params_insga = base_params; 
    params_nsga3 = base_params; 
    params_nsga3.p = 99;
    
    params_drl = base_params;
    params_drl.drl_train_episodes = 20000;
    params_drl.drl_batch_size = 64;
    params_drl.drl_hidden = [128, 64];
    % [REMODDPG修改-01 | 2026-09-22]
    % 原因：修复S1/S2中推理前沿多样性不足；所有场景固定使用同一组参数，
    % 避免为了改善单个场景结果而进行逐场景调参。
    params_drl.drl_preference_bins = 21;
    params_drl.drl_elites_per_bin = 4;
    params_drl.drl_inference_candidates_per_preference = 8;
    params_drl.drl_inference_noise = [0.02, 0.05, 0.10];
    
    % --- 2026-11-30: experiment protocol fingerprint, saved with every result ---
    % Results from different generations / Eq8 / memory settings must not be
    % mixed by the summarizer; the id encodes the protocol.
    protocol = struct();
    protocol.schema_version = 2;
    protocol.rewrite_version = '2026-11-30';
    protocol.runtime_generations = runtime_gens;
    protocol.planning_generations = planning_gens;
    protocol.hmd_eq8_enabled = logical(params_my_nsga.eq8_enabled);
    protocol.hmd_memory_ratio = params_my_nsga.memory_ratio;
    protocol.nsga_memory_ratio = params_nsga.memory_ratio;
    protocol.hmd_safety_enabled = logical(safety_on);
    protocol.hmd_safety_size = safety_k;
    protocol.warmup_enabled = isempty(getenv('M4_WARMUP')) || ...
        strcmpi(getenv('M4_WARMUP'), '1');
    protocol.warmup_generations = runtime_gens;
    protocol.delay_objective = delay_obj;
    protocol.lambda = lambda_obj;
    protocol.energy_model = 'kappa';
    protocol.kappa = 1e-28;
    protocol.cycles_per_bit = 1000;
    protocol.control_seconds = control_seconds;
    protocol.nominal_control_seconds = nominal_control_seconds;
    if lambda_obj == 0
        protocol.selection_rule = 'deadline_energy_min';
    else
        protocol.selection_rule = sprintf('deadline_weighted_lambda%.2f', lambda_obj);
    end
    protocol.num_runs = num_stat_runs;
    protocol.n_slots = nSlots;
    protocol.scenario_id = scenario_id;
    protocol.algorithm_params = struct( ...
        'HMD_NSGA_II', params_my_nsga, 'NSGA_II', params_nsga, ...
        'MOEA_D', params_moead, 'INSGA_II', params_insga, ...
        'NSGA_III', params_nsga3, 'MODDPG', params_drl);
    protocol.source_sha256 = experimentCodeHash(mfilename('fullpath'));
    protocol.id = sprintf(['rev20261130v2_rt%d_plan%d_eq8_%d_' ...
        'hmdmem%s_nsgamem%s_warm%d_safe%d_k%d_lam%.2f_obj%s_r%d_s%d_code%s'], ...
        runtime_gens, planning_gens, double(params_my_nsga.eq8_enabled), ...
        sprintf('%.17g', params_my_nsga.memory_ratio), ...
        sprintf('%.17g', params_nsga.memory_ratio), ...
        double(protocol.warmup_enabled), double(safety_on), safety_k, ...
        lambda_obj, delay_obj, num_stat_runs, nSlots, ...
        protocol.source_sha256(1:12));
    fprintf('Protocol: %s\n', protocol.id);

    % Each method solves the same planning instance before the task releases.
    planning_seed = 800000 + scenario_id;
    planners = {@HMD_NSGA_II, @DNSGA_II, @MOEAD, @INSGA_II, @NSGA_III, @REMODDPG_Baseline};
    planner_params = {params_my_nsga, params_nsga, params_moead, params_insga, params_nsga3, params_drl};
    % Planning copies use the design-time budget, not the runtime budget.
    for a = 1:numel(planner_params)
        planner_params{a}.T_max = planning_gens;
    end
    planned_problems = struct();
    for a = 1:numel(alg_names_for_results)
        key = alg_names_for_results{a};
        [planned_problems.(key), plan] = planFogDeployment( ...
            problem, planner_params{a}, planning_seed, planners{a});
        deployment_plans{s_idx}.(key) = plan;
        fprintf(['Offline deployment %s: %.3f s, %d/%d search evaluations, ' ...
                 'feasible=%d\n'], key, plan.Seconds, plan.SearchEvaluations, ...
                 plan.EvaluationBudget, plan.FeasiblePlanningSchedule);
    end

    % --- Runtime warm-up (not recorded) ---
    % The first fixed-deployment calls otherwise pay MATLAB JIT, allocation
    % and first-branch costs inside run 1; the measured DecisionSeconds then
    % inflates and can flip the 5-s deadline.  Set M4_WARMUP=0 to skip.
    warmup_flag = getenv('M4_WARMUP');
    if isempty(warmup_flag) || strcmpi(warmup_flag, '1')
        warmup_seed = 987654321;
        warmup_generations = base_params.T_max;
        fprintf('Runtime warm-up (fixed deployment, %d generations)...\n', warmup_generations);
        for a = 1:numel(alg_names_for_results)
            key = alg_names_for_results{a};
            if strcmp(key, 'DRL_Baseline')
                % Planning already trained and inferred the DRL policy; its
                % per-slot inference is cheap and is warmed by run 1 training.
                continue;
            end
            warm_problem = configureFactoryChannel(planned_problems.(key), warmup_seed);
            warm_params = planner_params{a};
            warm_params.T_max = warmup_generations;
            rng(warmup_seed + a, 'twister');
            feval(planners{a}, warm_problem, warm_params, []);
        end
        fprintf('Runtime warm-up complete.\n');
    end

    current_scenario_all_run_final_fronts = cell(length(alg_names_for_results), nSlots, num_stat_runs);
    % 2026-12-01 E1: save per-point Tmax aligned with front objectives.
    current_scenario_all_run_final_front_tmax = cell(length(alg_names_for_results), nSlots, num_stat_runs);
    all_combined_solutions_for_global_pf = cell(num_stat_runs, nSlots);
   
    %% 6. 统计运行循环
    for run_idx = 1:num_stat_runs
        seed_value = (scenario_id - 1) * 1000 + run_idx;
        rng(seed_value);

        % 信道现在按“运行时隙”刷新，见时隙循环开头。
        % Train the channel-conditioned policy before this run's first task.
        % These channel seeds are disjoint from the evaluated slot seeds.
        training_seed = 900000000 + scenario_id*100000 + run_idx*1000;
        training_problem = configureFactoryChannel( ...
            planned_problems.DRL_Baseline, training_seed);
        training_params = params_drl;
        training_params.drl_channel_training_seed = training_seed;
        training_params.drl_channel_training_count = 32;
        training_params.drl_train_only = true;
        rng(training_seed, 'twister');
        [~, REMODDP_agent, REMODDP_training_info] = REMODDPG_Baseline( ...
            training_problem, training_params, []);
        all_REMODDP_training_info{s_idx,run_idx} = REMODDP_training_info;
        rng(seed_value, 'twister');
        LastSlotArchive_MyNSGA = [];
        LastSlotArchive_NSGA2 = [];
        
        % % --- 🌟 修复并恢复精确求解器 ---
        % fprintf('\n【Run %d】动态阴影已刷新 → 正在跑传统的剪枝精确求解器 (耗时较长)...\n', run_idx);
        % [Exact_PF_this_run, time_exact] = exact_enumeration_solver(problem);
        % 
        % % 将当次环境跑出来的精确前沿单独存起来！(不参与IGD计算，纯留档)
        % all_pruned_exact_pfs{run_idx} = Exact_PF_this_run;

        %% 7. 时隙循环
        for t_slot = 1:nSlots
            fprintf('场景%d-运行%d: 执行时隙 %d/%d\n', scenario_id, run_idx, t_slot, nSlots);

            % 每时隙刷新工厂信道。同一时隙内所有算法共用同一 realization，
            % 但各自在自身离线规划的部署上重建链路表。
            slot_channel_seed = seed_value * 100 + t_slot;
            run_problems = struct();
            for a = 1:numel(alg_names_for_results)
                key = alg_names_for_results{a};
                run_problems.(key) = configureFactoryChannel( ...
                    planned_problems.(key), slot_channel_seed);
            end
            channel_seeds(s_idx, run_idx, t_slot) = slot_channel_seed;

            % 1. HMD-NSGA-II
            slot_problem = run_problems.MyNSGA_II;
            slot_timer = tic;
            Pop_MyNSGA = HMD_NSGA_II(slot_problem, params_my_nsga, LastSlotArchive_MyNSGA);
            all_scenario_results.MyNSGA_II.SolverRuntime{s_idx}(run_idx, t_slot) = toc(slot_timer);
            Archive_MyNSGA = getFirstFront(FindAllFronts(Pop_MyNSGA));
            [slot_decisions.MyNSGA_II{s_idx, run_idx, t_slot}, ...
                all_scenario_results.MyNSGA_II.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_MyNSGA, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.MyNSGA_II.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.MyNSGA_II.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.MyNSGA_II{s_idx, run_idx, t_slot}, nominal_control_index);
            [~, feasible_indices] = meanFeasibleFrontTmax(Archive_MyNSGA);
            LastSlotArchive_MyNSGA = Archive_MyNSGA(feasible_indices);
            if safety_on
                % Dual-archive transfer: keep low-Tmax feasible schedules that
                % the (mean-delay, energy) non-dominated front would discard.
                LastSlotArchive_MyNSGA = [LastSlotArchive_MyNSGA; ...
                    extractSafetyParticles(Pop_MyNSGA, safety_k)];
            end
            
            % 2. NSGA-II
            slot_problem = run_problems.NSGA_II;
            slot_timer = tic;
            Pop_NSGA2 = DNSGA_II(slot_problem, params_nsga, LastSlotArchive_NSGA2);
            all_scenario_results.NSGA_II.SolverRuntime{s_idx}(run_idx, t_slot) = toc(slot_timer);
            Archive_NSGA2 = getFirstFront(FindAllFronts(Pop_NSGA2));
            [~, feasible_indices_NSGA2] = meanFeasibleFrontTmax(Archive_NSGA2);
            LastSlotArchive_NSGA2 = Archive_NSGA2(feasible_indices_NSGA2);
            [slot_decisions.NSGA_II{s_idx, run_idx, t_slot}, ...
                all_scenario_results.NSGA_II.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_NSGA2, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.NSGA_II.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.NSGA_II.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.NSGA_II{s_idx, run_idx, t_slot}, nominal_control_index);
            
            % 3. MOEA/D
            slot_problem = run_problems.MOEA_D;
            slot_timer = tic;
            Pop_MOEAD = MOEAD(slot_problem, params_moead, []);
            all_scenario_results.MOEA_D.SolverRuntime{s_idx}(run_idx, t_slot) = toc(slot_timer);
            % Match the other methods: evaluate indicators and schedule
            % selection on MOEA/D's first non-dominated front, not its full
            % decomposition population. Keep distinct individuals intact.
            Archive_MOEAD = getFirstFront(FindAllFronts(Pop_MOEAD));
            [slot_decisions.MOEA_D{s_idx, run_idx, t_slot}, ...
                all_scenario_results.MOEA_D.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_MOEAD, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.MOEA_D.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.MOEA_D.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.MOEA_D{s_idx, run_idx, t_slot}, nominal_control_index);
            
            % 4. INSGA-II
            slot_problem = run_problems.INSGA_II;
            slot_timer = tic;
            Pop_INSGA = INSGA_II(slot_problem, params_insga, []);
            all_scenario_results.INSGA_II.SolverRuntime{s_idx}(run_idx, t_slot) = toc(slot_timer);
            Archive_INSGA = getFirstFront(FindAllFronts(Pop_INSGA));
            [slot_decisions.INSGA_II{s_idx, run_idx, t_slot}, ...
                all_scenario_results.INSGA_II.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_INSGA, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.INSGA_II.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.INSGA_II.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.INSGA_II{s_idx, run_idx, t_slot}, nominal_control_index);
            
            % 5. NSGA-III
            slot_problem = run_problems.NSGA_III;
            slot_timer = tic;
            Pop_NSGA3 = NSGA_III(slot_problem, params_nsga3, []);
            all_scenario_results.NSGA_III.SolverRuntime{s_idx}(run_idx, t_slot) = toc(slot_timer);
            Archive_NSGA3 = getFirstFront(FindAllFronts(Pop_NSGA3));
            [slot_decisions.NSGA_III{s_idx, run_idx, t_slot}, ...
                all_scenario_results.NSGA_III.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_NSGA3, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.NSGA_III.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.NSGA_III.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.NSGA_III{s_idx, run_idx, t_slot}, nominal_control_index);
            
            % 6. REMODDPG
            slot_problem = run_problems.DRL_Baseline;
            slot_timer = tic;
            [Pop_DRL, REMODDP_agent, remoddp_info] = REMODDPG_Baseline(slot_problem, params_drl, REMODDP_agent);
            all_scenario_results.DRL_Baseline.SolverRuntime{s_idx}(run_idx, t_slot) = remoddp_info.InferenceTime;
            Archive_DRL = getFirstFront(FindAllFronts(Pop_DRL));
            [slot_decisions.DRL_Baseline{s_idx, run_idx, t_slot}, ...
                all_scenario_results.DRL_Baseline.FrontMeanTmax{s_idx}(run_idx, t_slot)] = ...
                selectSlotSchedule(Archive_DRL, slot_problem.Tslot, control_seconds, slot_timer, lambda_obj);
            [all_scenario_results.DRL_Baseline.Runtime{s_idx}(run_idx, t_slot), ...
                all_scenario_results.DRL_Baseline.Tmax{s_idx}(run_idx, t_slot)] = ...
                selectedDecisionMetrics(slot_decisions.DRL_Baseline{s_idx, run_idx, t_slot}, nominal_control_index);
            trained_in_slot(s_idx,run_idx,t_slot) = remoddp_info.WasTrained;
            assert(~remoddp_info.WasTrained, ...
                'MODDPG unexpectedly retrained during the scheduling slot.');
            % Energy components are solution-dependent under the node-resolved
            % computation-energy model, so re-evaluate the selected schedule
            % instead of subtracting a constant fog term.
            for key = alg_names_for_results
                choices = slot_decisions.(key{1}){s_idx,run_idx,t_slot};
                prob_key = run_problems.(key{1});
                for b = find([choices.DeadlineMet])
                    eval_one = prob_key.objFunc(struct('Position', choices(b).Position), prob_key);
                    if isfield(eval_one,'ComputationEnergy')
                        choices(b).FogEnergy = eval_one.ComputationEnergy;
                        choices(b).RadioEnergy = eval_one.TransmissionEnergy;
                    end
                    choices(b).Energy = eval_one.RawObjectives(2);
                    choices(b).ExecutionTmax = eval_one.Tmax;
                end
                slot_decisions.(key{1}){s_idx,run_idx,t_slot} = choices;
            end
            % --- 收集前沿数据用于指标计算 ---
            current_scenario_all_run_final_fronts{1, t_slot, run_idx} = getObjectivesMatrix(Archive_MyNSGA);
            current_scenario_all_run_final_fronts{2, t_slot, run_idx} = getObjectivesMatrix(Archive_NSGA2);
            current_scenario_all_run_final_fronts{3, t_slot, run_idx} = getObjectivesMatrix(Archive_MOEAD);
            current_scenario_all_run_final_fronts{4, t_slot, run_idx} = getObjectivesMatrix(Archive_INSGA);
            current_scenario_all_run_final_fronts{5, t_slot, run_idx} = getObjectivesMatrix(Archive_NSGA3);
            current_scenario_all_run_final_fronts{6, t_slot, run_idx} = getObjectivesMatrix(Archive_DRL);
            % E1: same row order/filter as getObjectivesMatrix.
            current_scenario_all_run_final_front_tmax{1, t_slot, run_idx} = getFrontTmaxVector(Archive_MyNSGA);
            current_scenario_all_run_final_front_tmax{2, t_slot, run_idx} = getFrontTmaxVector(Archive_NSGA2);
            current_scenario_all_run_final_front_tmax{3, t_slot, run_idx} = getFrontTmaxVector(Archive_MOEAD);
            current_scenario_all_run_final_front_tmax{4, t_slot, run_idx} = getFrontTmaxVector(Archive_INSGA);
            current_scenario_all_run_final_front_tmax{5, t_slot, run_idx} = getFrontTmaxVector(Archive_NSGA3);
            current_scenario_all_run_final_front_tmax{6, t_slot, run_idx} = getFrontTmaxVector(Archive_DRL);
            
            % --- 收集【本次运行、本时隙】所有算法产生的解，用于构建专属PF* ---
            temp_objs = {getObjectivesMatrix(Archive_MyNSGA), getObjectivesMatrix(Archive_NSGA2), ...
                         getObjectivesMatrix(Archive_MOEAD), getObjectivesMatrix(Archive_INSGA), ...
                         getObjectivesMatrix(Archive_NSGA3), getObjectivesMatrix(Archive_DRL)};
            % 注意：这里不再是全局汇总，而是严格对应 run_idx 存储
            all_combined_solutions_for_global_pf{run_idx, t_slot} = vertcat(temp_objs{~cellfun('isempty', temp_objs)});
            fprintf('Completed S%d run %d/%d slot %d/%d at %s.\n', ...
                scenario_id, run_idx, num_stat_runs, t_slot, nSlots, ...
                char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
        end

        % --- Per-run checkpoint (save-only; does not change selection) ---
        checkpoint_flag = getenv('M4_CHECKPOINT');
        if isempty(checkpoint_flag) || strcmpi(checkpoint_flag, '1')
            checkpoint_file = fullfile(output_timestamp_folder, ...
                sprintf('RAW_CHECKPOINT_S%d_run%03d.mat', scenario_id, run_idx));
            try
                save(checkpoint_file, 'all_scenario_results', 'slot_decisions', ...
                    'channel_seeds', 'deployment_plans', 'all_REMODDP_training_info', ...
                    'trained_in_slot', 'current_scenario_all_run_final_fronts', ...
                    'current_scenario_all_run_final_front_tmax', ...
                    'protocol', '-v7.3');
                fprintf('Checkpoint saved: %s\n', checkpoint_file);
            catch ME
                fprintf('Checkpoint failed (run continues): %s\n', ME.message);
            end
        end
    end

    %% 8. 后处理：在场景-时隙共享的归一化空间中计算指标
    fprintf('\n===== 场景 %d 运行完毕，正在统一归一化并计算指标... =====\n', scenario_id);

    % 原始参考前沿供物理量画图；归一化参考前沿供指标复现。
    scenario_reference_fronts = cell(num_stat_runs, nSlots);
    scenario_normalized_reference_fronts = cell(num_stat_runs, nSlots);
    scenario_normalization_bounds = repmat(struct( ...
        'IdealPoint', [], 'WorstPoint', [], 'ObjectiveRange', [], ...
        'HVReferencePoint', [1.1, 1.1]), nSlots, 1);

    for t_slot = 1:nSlots
        % 1. 汇总当前场景、当前时隙下所有算法和所有独立运行的有效解。
        all_objs_this_scenario_slot = [];
        for r_idx = 1:num_stat_runs
            objs = all_combined_solutions_for_global_pf{r_idx, t_slot};
            if ~isempty(objs)
                valid_mask = ~any(objs >= 1e9 | isnan(objs) | isinf(objs), 2);
                all_objs_this_scenario_slot = [all_objs_this_scenario_slot; objs(valid_mask, :)]; %#ok<AGROW>
            end
        end

        if isempty(all_objs_this_scenario_slot)
            % Successful-front metrics are undefined for this entire slot.
            for alg = alg_names_for_results
                for metric = {'IGD','HV','Spacing','Spread'}
                    all_scenario_results.(alg{1}).(metric{1}){s_idx}(:,t_slot) = NaN;
                end
            end
            continue
        end

        % 2. 所有 30 轮共享同一组 ideal/worst 边界。
        ideal_point = min(all_objs_this_scenario_slot, [], 1);
        worst_point = max(all_objs_this_scenario_slot, [], 1);
        objective_range = worst_point - ideal_point;
        objective_range(objective_range < 1e-12) = 1;
        hv_reference_point = [1.1, 1.1];
        num_objectives = numel(ideal_point);

        scenario_normalization_bounds(t_slot).IdealPoint = ideal_point;
        scenario_normalization_bounds(t_slot).WorstPoint = worst_point;
        scenario_normalization_bounds(t_slot).ObjectiveRange = objective_range;
        scenario_normalization_bounds(t_slot).HVReferencePoint = hv_reference_point;

        fprintf('  时隙 %d: ideal=[%.6g %.6g], worst=[%.6g %.6g]\n', ...
            t_slot, ideal_point(1), ideal_point(2), worst_point(1), worst_point(2));

        for r_idx = 1:num_stat_runs
            % 3. 本轮的经验参考前沿仍由本轮全部算法的并集构建。
            all_objs_this_run = all_combined_solutions_for_global_pf{r_idx, t_slot};
            if ~isempty(all_objs_this_run)
                valid_mask = ~any(all_objs_this_run >= 1e9 | isnan(all_objs_this_run) | isinf(all_objs_this_run), 2);
                all_objs_this_run = all_objs_this_run(valid_mask, :);
            end

            raw_reference_front = [];
            if ~isempty(all_objs_this_run)
                ref_idx = FindNonDominatedSolutions(all_objs_this_run);
                raw_reference_front = all_objs_this_run(ref_idx, :);
                raw_reference_front = unique(raw_reference_front, 'rows', 'stable');
                [~, sort_idx] = sort(raw_reference_front(:, 1));
                raw_reference_front = raw_reference_front(sort_idx, :);
            end
            % [后处理修复-01 | 2026-09-24]
            % 极端场景中，某次运行可能没有任何算法返回有效前沿。此时普通
            % 空数组为0x0，不能与1x2归一化边界做隐式扩展运算。将其显式
            % 保存为0xM目标矩阵，使该轮IGD/HV保持NaN而不中断全部后处理。
            if isempty(raw_reference_front)
                raw_reference_front = zeros(0, num_objectives);
                normalized_reference_front = zeros(0, num_objectives);
            else
                if size(raw_reference_front, 2) ~= num_objectives
                    error('M4:ReferenceObjectiveDimensionMismatch', ...
                        ['场景 %d 时隙 %d 运行 %d 的参考前沿包含%d个目标，' ...
                         '但归一化边界包含%d个目标。'], ...
                        scenario_id, t_slot, r_idx, ...
                        size(raw_reference_front, 2), num_objectives);
                end
                normalized_reference_front = ...
                    (raw_reference_front - ideal_point) ./ objective_range;
            end

            scenario_reference_fronts{r_idx, t_slot} = raw_reference_front;
            scenario_normalized_reference_fronts{r_idx, t_slot} = normalized_reference_front;

            % 4. IGD/HV/Spacing/Spread 全部在同一归一化空间中计算。
            for alg_idx = 1:length(alg_names_for_results)
                current_alg_name = alg_names_for_results{alg_idx};
                raw_archive = current_scenario_all_run_final_fronts{alg_idx, t_slot, r_idx};
                if ~isempty(raw_archive)
                    valid_mask = ~any(raw_archive >= 1e9 | isnan(raw_archive) | isinf(raw_archive), 2);
                    raw_archive = raw_archive(valid_mask, :);
                    raw_archive = unique(raw_archive, 'rows', 'stable');
                end
                % [后处理修复-01 | 2026-09-24]
                % 对单个算法的空前沿采用相同的0xM表示，避免S8等场景下
                % 0x0空数组与1xM边界相减产生“数组大小不兼容”。
                if isempty(raw_archive)
                    raw_archive = zeros(0, num_objectives);
                    normalized_archive = zeros(0, num_objectives);
                else
                    if size(raw_archive, 2) ~= num_objectives
                        error('M4:ArchiveObjectiveDimensionMismatch', ...
                            ['场景 %d 时隙 %d 运行 %d 算法%s的前沿包含%d个目标，' ...
                             '但归一化边界包含%d个目标。'], ...
                            scenario_id, t_slot, r_idx, current_alg_name, ...
                            size(raw_archive, 2), num_objectives);
                    end
                    normalized_archive = ...
                        (raw_archive - ideal_point) ./ objective_range;
                end

                runtime_for_this_run = ...
                    all_scenario_results.(current_alg_name).Runtime{s_idx}(r_idx, t_slot);
                temp_archive_for_metrics = ...
                    createArchiveFromObjectives(normalized_archive, runtime_for_this_run);
                metrics_current_run = CalculateMetricsOnly(temp_archive_for_metrics, ...
                    normalized_reference_front, hv_reference_point);

                all_scenario_results.(current_alg_name).IGD{s_idx}(r_idx, t_slot) = metrics_current_run.IGD;
                all_scenario_results.(current_alg_name).HV{s_idx}(r_idx, t_slot) = metrics_current_run.HV;
                all_scenario_results.(current_alg_name).Spacing{s_idx}(r_idx, t_slot) = metrics_current_run.Spacing;
                all_scenario_results.(current_alg_name).Spread{s_idx}(r_idx, t_slot) = metrics_current_run.Spread;
                all_scenario_results.(current_alg_name).NumFeasibleSolutions{s_idx}(r_idx, t_slot) = metrics_current_run.NumFeasibleSolutions;
            end
        end
    end

    all_reference_fronts{s_idx} = scenario_reference_fronts;
    all_normalized_reference_fronts{s_idx} = scenario_normalized_reference_fronts;
    all_metric_normalization_bounds{s_idx} = scenario_normalization_bounds;

    fprintf('===== 场景 %d 归一化指标计算完成 =====\n', scenario_id);
    clear all_combined_solutions_for_global_pf scenario_reference_fronts ...
        scenario_normalized_reference_fronts scenario_normalization_bounds;
end % 场景循环结束

%% 9. 最终结果展示和保存
fprintf('\n============== 所有场景执行完毕，正在输出最终结果 ===============\n');
statistical_results_to_save = struct(); 
s_idx_to_display_plot = num_scenarios;
t_slot_to_display_plot = nSlots;
current_scenario_display_info = experimental_scenarios{s_idx_to_display_plot};
current_scenario_display_name = sprintf('S%d_I%d_M%d_R2%dx%d', ...
                                        scenario_id, current_scenario_display_info{1}, ...
                                        current_scenario_display_info{2}, ...
                                        current_scenario_display_info{3}, ...
                                        current_scenario_display_info{4});
statistical_results_to_save.(current_scenario_display_name) = struct();

fprintf('\n--- 场景 %d (I=%d, M=%d, R2=%dx%d) 的平均性能 (时隙 %d) ---\n', ...
        scenario_id, current_scenario_display_info{1}, ...
        current_scenario_display_info{2}, current_scenario_display_info{3}, ...
        current_scenario_display_info{4}, t_slot_to_display_plot);
fprintf('------------------------------------------------------------------\n');
slot_field_name_for_save = sprintf('Slot_%d', t_slot_to_display_plot);
statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save) = struct();

for alg_name = alg_names_for_results
    current_alg_name = alg_name{1};
    
    avg_igd = mean(all_scenario_results.(current_alg_name).IGD{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_igd = std(all_scenario_results.(current_alg_name).IGD{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_hv = mean(all_scenario_results.(current_alg_name).HV{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_hv = std(all_scenario_results.(current_alg_name).HV{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_spacing = mean(all_scenario_results.(current_alg_name).Spacing{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_spacing = std(all_scenario_results.(current_alg_name).Spacing{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_spread = mean(all_scenario_results.(current_alg_name).Spread{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_spread = std(all_scenario_results.(current_alg_name).Spread{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_runtime = mean(all_scenario_results.(current_alg_name).Runtime{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_runtime = std(all_scenario_results.(current_alg_name).Runtime{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    
    avg_solver_runtime = mean(all_scenario_results.(current_alg_name).SolverRuntime{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_solver_runtime = std(all_scenario_results.(current_alg_name).SolverRuntime{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_tmax = mean(all_scenario_results.(current_alg_name).Tmax{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    std_tmax = std(all_scenario_results.(current_alg_name).Tmax{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    n_selected_tmax = nnz(isfinite(all_scenario_results.(current_alg_name).Tmax{s_idx_to_display_plot}(:, t_slot_to_display_plot)));
    avg_front_tmax = mean(all_scenario_results.(current_alg_name).FrontMeanTmax{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    avg_num_feasible = mean(all_scenario_results.(current_alg_name).NumFeasibleSolutions{s_idx_to_display_plot}(:, t_slot_to_display_plot), 'omitnan');
    
    fprintf('    %s:\n', current_alg_name);
    fprintf('      IGD: %.4f (%.4f)\n', avg_igd, std_igd);
    fprintf('      HV: %.4f (%.4f)\n', avg_hv, std_hv);
    fprintf('      Spacing: %.4f (%.4f)\n', avg_spacing, std_spacing);
    fprintf('      Spread: %.4f (%.4f)\n', avg_spread, std_spread);
    fprintf('      Online decision time: %.4f (%.4f) s\n', avg_runtime, std_runtime);
    fprintf('      Solver-only time: %.4f (%.4f) s\n', avg_solver_runtime, std_solver_runtime);
    fprintf('      Avg Nondominated Solutions: %.1f\n', avg_num_feasible);
    fprintf('      Selected Tmax (%.2f s control, %d/%d deadline successes): %.4f (%.4f) s\n', ...
        nominal_control_seconds, n_selected_tmax, num_stat_runs, avg_tmax, std_tmax);
    fprintf('      Feasible-front mean Tmax: %.4f s\n', avg_front_tmax);
    
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).IGD_avg = avg_igd;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).IGD_std = std_igd;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).HV_avg = avg_hv;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).HV_std = std_hv;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Spacing_avg = avg_spacing;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Spacing_std = std_spacing;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Spread_avg = avg_spread;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Spread_std = std_spread;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Runtime_avg = avg_runtime;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Runtime_std = std_runtime;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).SolverRuntime_avg = avg_solver_runtime;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).SolverRuntime_std = std_solver_runtime;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).NumFeasibleSolutions_avg = avg_num_feasible;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Tmax_avg = avg_tmax;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Tmax_std = std_tmax;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).Tmax_n = n_selected_tmax;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).TmaxControlSeconds = nominal_control_seconds;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).FrontMeanTmax_avg = avg_front_tmax;
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).OfflineDeploymentSeconds = deployment_plans{s_idx_to_display_plot}.(current_alg_name).Seconds;
    if strcmp(current_alg_name, 'DRL_Baseline')
        training_seconds = cellfun(@(x) x.TrainingTime, all_REMODDP_training_info(s_idx_to_display_plot,:));
        statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).OfflineTrainingSeconds_avg = mean(training_seconds);
        statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).OfflineTrainingSeconds_std = std(training_seconds);
        fprintf('      Offline training: %.4f (%.4f) s per run; deployment: %.4f s\n', ...
            mean(training_seconds), std(training_seconds), deployment_plans{s_idx_to_display_plot}.(current_alg_name).Seconds);
    else
        statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).OfflineTrainingSeconds_avg = 0;
        statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).OfflineTrainingSeconds_std = 0;
        fprintf('      Offline deployment: %.4f s\n', deployment_plans{s_idx_to_display_plot}.(current_alg_name).Seconds);
    end
    decisions = slot_decisions.(current_alg_name)(s_idx_to_display_plot, :, t_slot_to_display_plot);
    hits = cellfun(@(d) [d.DeadlineMet], decisions, 'UniformOutput',false);
    hit_rate = 100 * mean(vertcat(hits{:}),1);
    statistical_results_to_save.(current_scenario_display_name).(slot_field_name_for_save).(current_alg_name).DeadlineMetPercent = hit_rate;
    fprintf('      Deadline met (%%): %s for controls %s s\n', mat2str(hit_rate,4), mat2str(control_seconds));
end

fprintf('  ----------------------------------------\n');
output_filename = fullfile(output_timestamp_folder, sprintf('Experiment_Statistical_Results_%s_Slot%d_%s.mat', current_scenario_display_name, t_slot_to_display_plot, string(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));

channel_config = rmfield(slot_problem.factoryChannel, {'seed','waveVectors','cosCoeff','sinCoeff'});
workload = problem.workload;
radio = problem.radio;
cyclesPerBit = problem.cyclesPerBit;
energyModel = problem.radio.energyModel;
kappa = problem.radio.kappa;
save(output_filename, ...
    'protocol', ...
    'workload','radio','cyclesPerBit','energyModel','kappa','trained_in_slot', ...
    'deployment_plans', 'channel_config', 'channel_seeds', ...
    'slot_decisions', 'control_seconds', 'nominal_control_seconds', ...
    'all_scenario_results', ...                
    'current_scenario_all_run_final_fronts', ...
    'current_scenario_all_run_final_front_tmax', ...
    'all_reference_fronts', ...                % [已修改] 替换为所有场景、所有运行的独立参考前沿矩阵合集
    'all_normalized_reference_fronts', ...
    'all_metric_normalization_bounds', ...
    'statistical_results_to_save', ...         
    'alg_names_for_results', ...
    'metric_names', ...
    'all_pruned_exact_pfs', ...
    'all_REMODDP_training_info', ...
    'params_drl', ...
    'scenario_id', ...
    'scenario_catalog', ...
    'experimental_scenarios', ...
    'current_scenario_config', ...
    'nSlots', ...
    'num_stat_runs');

fprintf('\n所有统计结果已保存到文件: %s\n', output_filename);
fprintf('\n============== 实验流程正常结束 ===============\n');
diary off;

%% 辅助函数
function [decision_seconds, selected_tmax] = selectedDecisionMetrics(choices, nominal_index)
    selected = choices(nominal_index);
    decision_seconds = selected.DecisionSeconds;
    selected_tmax = selected.ExecutionTmax;
    % A missed deadline has no dispatched schedule. Keep its Tmax missing;
    % DeadlineMetPercent retains the failed run in the denominator.
end

function first_front_archive = getFirstFront(fronts_cell_array)
    if ~isempty(fronts_cell_array) && ~isempty(fronts_cell_array{1})
        first_front_archive = fronts_cell_array{1};
    else
        first_front_archive = [];
    end
end

function obj_matrix = getObjectivesMatrix(archive_struct)
    if ~isempty(archive_struct)
        obj_matrix = vertcat(archive_struct.Objectives);
        valid_mask = ~any(obj_matrix >= 1e9 | isnan(obj_matrix) | isinf(obj_matrix), 2);
        obj_matrix = obj_matrix(valid_mask, :);
    else
        obj_matrix = [];
    end
end

function tmax_vector = getFrontTmaxVector(archive_struct)
% Same row filter as getObjectivesMatrix so Tmax stays aligned with objectives.
    if isempty(archive_struct)
        tmax_vector = [];
        return;
    end
    obj_matrix = vertcat(archive_struct.Objectives);
    valid_mask = ~any(obj_matrix >= 1e9 | isnan(obj_matrix) | isinf(obj_matrix), 2);
    tmax_vector = reshape([archive_struct.Tmax], [], 1);
    assert(numel(tmax_vector) == size(obj_matrix,1), ...
        'Front Tmax must align with archive objectives.');
    tmax_vector = tmax_vector(valid_mask);
end

function archive_struct_out = createArchiveFromObjectives(obj_matrix, runtime_val)
    if isempty(obj_matrix)
        archive_struct_out = [];
        return;
    end
    archive_struct_out = repmat(struct('Objectives', [], 'RunTime', NaN), size(obj_matrix, 1), 1);
    for i = 1:size(obj_matrix, 1)
        archive_struct_out(i).Objectives = obj_matrix(i,:);
        archive_struct_out(i).RunTime = runtime_val;
    end
end

function safety_set = extractSafetyParticles(pop, K)
% K feasible individuals with the smallest Tmax, regardless of dominance in
% (mean delay, energy). Used for dual-archive transfer across slots.
    safety_set = pop([]);
    if isempty(pop), return; end
    obj = vertcat(pop.Objectives);
    feasible = all(isfinite(obj) & obj < 1e9, 2);
    tmax = reshape([pop.Tmax], [], 1);
    candidates = find(feasible & isfinite(tmax));
    if isempty(candidates), return; end
    [~, order] = sort(tmax(candidates), 'ascend');
    candidates = candidates(order);
    safety_set = pop(candidates(1:min(K, numel(candidates))));
end
