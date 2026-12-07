%% Plot formal S5 ablation trends
% [Ablation rerun fix-02 | 2026-09-25]
% The plot contains only IGD, HV, and Spacing. Each curve is the mean
% across independent runs; the shaded band is +/- one standard deviation.

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end

% Permit standalone execution by loading the latest formal result.
if ~exist('all_results', 'var') || ~exist('alg_names', 'var')
    result_root = fullfile(script_dir, 'AblationResults_Output');
    result_files = dir(fullfile(result_root, '**', ...
        'Ablation_S5_Results_*.mat'));
    if isempty(result_files)
        error('AblationPlot:NoResultFile', ...
            ['No formal ablation result was found under %s. ' ...
             'Run Ablation_main.m first.'], result_root);
    end
    [~, latest_idx] = max([result_files.datenum]);
    latest_file = fullfile(result_files(latest_idx).folder, ...
        result_files(latest_idx).name);
    load(latest_file, 'all_results', 'alg_names', 'nSlots');
    output_folder = result_files(latest_idx).folder;
    fprintf('Loaded ablation result: %s\n', latest_file);
end

if ~exist('output_folder', 'var') || ~exist(output_folder, 'dir')
    output_folder = script_dir;
end
if ~exist('nSlots', 'var')
    nSlots = size(all_results.(alg_names{1}).IGD, 2);
end

expected_algorithms = {'HMD_Full', 'HMD_no_ISMM', 'HMD_no_LAMS', ...
    'HMD_no_Hybrid', 'HMD_no_Eq8', 'Standard_NSGAII'};
assert(isequal(alg_names, expected_algorithms), ...
    'AblationPlot:AlgorithmOrderMismatch', ...
    'The stored algorithm order does not match the formal ablation order.');

metrics = {'IGD', 'HV', 'Spacing'};
y_labels = {'Mean IGD', 'Mean HV', 'Mean Spacing'};
file_names = {'Ablation_Trend_IGD.pdf', ...
    'Ablation_Trend_HV.pdf', 'Ablation_Trend_Spacing.pdf'};
panel_titles = {'(a) IGD', '(b) HV', '(c) Spacing'};

labels = {'HMD-NSGA-II', 'w/o ISMM', 'w/o LAMS', ...
    'w/o Hybrid', 'w/o Diff.', 'NSGA-II'};
colors = [ ...
    0.90, 0.12, 0.06; ...
    0.12, 0.47, 0.71; ...
    0.17, 0.63, 0.17; ...
    1.00, 0.50, 0.00; ...
    0.10, 0.60, 0.60; ...
    0.42, 0.24, 0.60];
markers = {'o', 's', '^', 'd', 'v', 'x'};
slots = 1:nSlots;

set(0, 'DefaultTextInterpreter', 'latex');
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');

for m = 1:numel(metrics)
    metric = metrics{m};
    fig = figure('Color', 'w', 'Units', 'inches', ...
        'Position', [2, 2, 4, 3]);
    hold on;
    box on;
    plot_handles = gobjects(1, numel(alg_names));

    for a_idx = 1:numel(alg_names)
        name = alg_names{a_idx};
        data = all_results.(name).(metric);
        mean_values = mean(data, 1, 'omitnan');
        std_values = std(data, 0, 1, 'omitnan');
        lower_values = max(mean_values - std_values, 0);
        upper_values = mean_values + std_values;

        fill([slots, fliplr(slots)], ...
            [lower_values, fliplr(upper_values)], colors(a_idx, :), ...
            'FaceAlpha', 0.07, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
        plot_handles(a_idx) = plot(slots, mean_values, ...
            ['-', markers{a_idx}], 'Color', colors(a_idx, :), ...
            'LineWidth', 1.5, 'MarkerSize', 5, ...
            'MarkerFaceColor', colors(a_idx, :));
    end

    ax = gca;
    set(ax, 'XScale', 'linear', 'XTick', 1:nSlots, ...
        'TickLabelInterpreter', 'latex', 'FontSize', 10, ...
        'LineWidth', 1.1, 'TickDir', 'in', ...
        'Units', 'normalized', 'Position', [0.18, 0.17, 0.77, 0.73]);
    xlim([1, nSlots]);
    grid on;
    xlabel('Time Slot Index $t$', 'FontSize', 10);
    ylabel(y_labels{m}, 'FontSize', 10);
    title(panel_titles{m}, 'FontSize', 11);

    if strcmp(metric, 'Spacing')
        legend(plot_handles, labels, 'Interpreter', 'latex', ...
            'FontSize', 7, 'Location', 'northeast', ...
            'Orientation', 'vertical', 'NumColumns', 1, ...
            'Box', 'on');
    end

    output_path = fullfile(output_folder, file_names{m});
    % Use one fixed PDF canvas for all panels. Unlike exportgraphics,
    % print does not apply content-dependent tight cropping, so the three
    % axes remain strictly aligned when stacked in LaTeX.
    set(fig, 'PaperUnits', 'inches', ...
        'PaperPositionMode', 'manual', ...
        'PaperPosition', [0, 0, 4, 3], ...
        'PaperSize', [4, 3]);
    print(fig, output_path, '-dpdf', '-painters');
    close(fig);
    fprintf('Saved figure: %s\n', output_path);
end

fprintf('\nTerminal-slot ablation summary (t=%d)\n', nSlots);
fprintf('%s\n', repmat('-', 1, 105));
fprintf('%-22s | %-20s | %-20s | %-20s\n', ...
    'Configuration', 'IGD (Mean +/- Std)', ...
    'HV (Mean +/- Std)', 'Spacing (Mean +/- Std)');
fprintf('%s\n', repmat('-', 1, 105));
for a_idx = 1:numel(alg_names)
    name = alg_names{a_idx};
    igd = all_results.(name).IGD(:, end);
    hv = all_results.(name).HV(:, end);
    spacing = all_results.(name).Spacing(:, end);
    fprintf('%-22s | %.6f +/- %.6f | %.6f +/- %.6f | %.6f +/- %.6f\n', ...
        labels{a_idx}, mean(igd, 'omitnan'), std(igd, 0, 'omitnan'), ...
        mean(hv, 'omitnan'), std(hv, 0, 'omitnan'), ...
        mean(spacing, 'omitnan'), std(spacing, 0, 'omitnan'));
end
fprintf('%s\n', repmat('-', 1, 105));
