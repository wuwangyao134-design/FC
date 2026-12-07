% Generate publication-grade bar charts for:
%   1) Fig_Timing_Budget.pdf  (replaces Table X, single-column 3.5 x 2.55 in)
%   2) Fig_S8_Envelope_Replay.pdf (replaces Table XI, double-column 7.16 x 2.65 in)
% Data strictly from verified Dec 2-3 formal batches & S8 offline replay logs.

clear; clc;
outDir = fullfile(fileparts(mfilename('fullpath')), 'figures_out');
if ~exist(outDir, 'dir'), mkdir(outDir); end

% Okabe-Ito / IEEE muted colorblind-safe palette
cNavy   = [0.169, 0.357, 0.518]; % #2B5B84  HMD-NSGA-II / T_dec
cOrange = [0.851, 0.420, 0.263]; % #D96B43  T_max / MODDPG
cSlate  = [0.353, 0.396, 0.447]; % #5A6572  T_ctrl
cSage   = [0.357, 0.557, 0.490]; % #5B8E7D  NSGA-II
cTeal   = [0.478, 0.659, 0.788]; % #7AA8C9  NSGA-III
cGold   = [0.878, 0.690, 0.298]; % #E0B04C  INSGA-II
cPurple = [0.576, 0.482, 0.678]; % #937BAD  MOEA/D
cRed    = [0.769, 0.180, 0.180]; % #C42E2E  Deadline dashed line
cLightO = [0.929, 0.694, 0.588]; % Lighter orange for S8 infeasible min-front T_max

%% ========================================================================
%  FIGURE 1: End-to-End Timing Budget Breakdown (S1, S5, S7, S8)
% =========================================================================
f1 = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 3.55 2.65], 'Color', 'w');
ax1 = axes('Parent', f1, 'Units', 'normalized', 'Position', [0.14 0.16 0.82 0.65]);
hold(ax1, 'on');

scens = {'S1', 'S5', 'S7', 'S8*'};
T_dec  = [0.781, 1.075, 1.540, 3.269];
T_ctrl = [0.100, 0.100, 0.100, 0.100];
T_max  = [4.093, 3.760, 3.301, 3.737]; % S1/S5/S7 met-slot mean; S8 median min-front T_max
T_tot  = T_dec + T_ctrl + T_max;
dsrStr = {'100%', '100%', '69.7%', '0%'};

x = 1:4;
bw = 0.52;

% Draw bars manually so S8 T_max can have lighter fill + dashed edge
for k = 1:4
    % T_dec
    rectangle('Parent', ax1, 'Position', [x(k)-bw/2, 0, bw, T_dec(k)], ...
        'FaceColor', cNavy, 'EdgeColor', 'none');
    % T_ctrl
    rectangle('Parent', ax1, 'Position', [x(k)-bw/2, T_dec(k), bw, T_ctrl(k)], ...
        'FaceColor', cSlate, 'EdgeColor', 'none');
    % T_max
    if k < 4
        rectangle('Parent', ax1, 'Position', [x(k)-bw/2, T_dec(k)+T_ctrl(k), bw, T_max(k)], ...
            'FaceColor', cOrange, 'EdgeColor', 'none');
    else
        rectangle('Parent', ax1, 'Position', [x(k)-bw/2, T_dec(k)+T_ctrl(k), bw, T_max(k)], ...
            'FaceColor', cLightO, 'EdgeColor', cOrange, 'LineStyle', '--', 'LineWidth', 0.9);
    end
    
    % Internal labels for T_dec and T_max
    if T_dec(k) >= 0.75
        text(ax1, x(k), T_dec(k)/2, sprintf('%.2f', round(T_dec(k), 2)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'Color', 'w', 'FontName', 'Times New Roman', 'FontSize', 7.5, 'FontWeight', 'bold');
    end
    text(ax1, x(k), T_dec(k)+T_ctrl(k)+T_max(k)/2, sprintf('%.2f', round(T_max(k), 2)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Color', 'w', 'FontName', 'Times New Roman', 'FontSize', 7.5, 'FontWeight', 'bold');
    
    % Top annotation: Total + DSR
    if k < 4
        topY = T_tot(k) + 0.18;
        lblCol = [0.15 0.15 0.15];
        if k == 3, lblCol = cRed; end
        text(ax1, x(k), topY, sprintf('%.2f s\n(%s)', round(T_tot(k), 2), dsrStr{k}), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'Color', lblCol, 'FontName', 'Times New Roman', 'FontSize', 7.3, 'FontWeight', 'bold');
    else
        text(ax1, x(k), T_tot(k) + 0.16, sprintf('7.11 s*\n(0%% DSR)'), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'Color', cRed, 'FontName', 'Times New Roman', 'FontSize', 7.3, 'FontWeight', 'bold');
    end
end

% Deadline line at 5.0 s
hDL = plot(ax1, [0.48, 4.52], [5.0, 5.0], '--', 'Color', cRed, 'LineWidth', 1.25);

% Legend proxies (include red dashed deadline cleanly in legend -> zero overlap)
p1 = patch(ax1, NaN, NaN, cNavy,   'EdgeColor', 'none');
p2 = patch(ax1, NaN, NaN, cSlate,  'EdgeColor', 'none');
p3 = patch(ax1, NaN, NaN, cOrange, 'EdgeColor', 'none');
p4 = patch(ax1, NaN, NaN, cLightO, 'EdgeColor', cOrange, 'LineStyle', '--', 'LineWidth', 0.8);

lg1 = legend(ax1, [p1, p2, p3, p4, hDL], ...
    {'T_{dec}', 'T_{ctrl} (0.10 s)', 'Sel. T_{max}', 'S8 min T_{max}', '\Deltat = 5.0 s'}, ...
    'Orientation', 'horizontal', 'NumColumns', 3, 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 7.1, 'Location', 'northoutside');
lg1.Position = [0.06, 0.865, 0.90, 0.12];

set(ax1, 'XTick', x, 'XTickLabel', scens, 'XLim', [0.48, 4.52], 'YLim', [0, 8.65], ...
    'YTick', 0:1:8, 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', 8.5, ...
    'TickDir', 'out', 'LineWidth', 0.75, 'YGrid', 'on', 'GridAlpha', 0.15, 'GridLineStyle', ':');
% Add clean upward arrowhead at top of y-axis, well below legend
plot(ax1, 0.48, 8.65, '^', 'MarkerSize', 3.8, 'MarkerFaceColor', [0.15 0.15 0.15], ...
    'MarkerEdgeColor', [0.15 0.15 0.15], 'Clipping', 'off', 'HandleVisibility', 'off');
ylabel(ax1, 'Per-Slot Time (s)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
xlabel(ax1, 'Scenario (300 run-slots each; *S8 median lower bound)', 'FontName', 'Times New Roman', 'FontSize', 8);

set(f1, 'PaperUnits', 'inches', 'PaperSize', [3.55 2.65], 'PaperPosition', [0 0 3.55 2.65]);
print(f1, fullfile(outDir, 'Fig_Timing_Budget.pdf'), '-dpdf', '-painters');
print(f1, fullfile(outDir, 'Fig_Timing_Budget.png'), '-dpng', '-r300');
close(f1);

%% ========================================================================
%  FIGURE 2: S8 Envelope Coverage & Archive Replay (Double-column 1x2)
% =========================================================================
f2 = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 7.16 2.65], 'Color', 'w');

methods = {'HMD-NSGA-II', 'NSGA-II', 'NSGA-III', 'INSGA-II', 'MOEA/D', 'MODDPG'};
cols = {cNavy, cSage, cTeal, cGold, cPurple, cOrange};

% Panel (a): Coverage (%) & Replay DSR (%) across 4 key budget regimes
axA = axes('Parent', f2, 'Units', 'normalized', 'Position', [0.065 0.18 0.42 0.66]);
hold(axA, 'on');

regimesA = {'Cap 4.0 s', 'Cap 4.5 s', 'Replay 7.0 s', 'Replay 8.0 s'};
% rows = regimes, cols = methods (HMD, NSGA-II, NSGA-III, INSGA-II, MOEA/D, MODDPG)
covData = [
    96.0,  77.0,  67.7,  43.0,   2.7,   0.0;  % Cap 4.0 s (no T_dec)
   100.0, 100.0, 100.0, 100.0,  43.3,  33.3;  % Cap 4.5 s (no T_dec)
    17.0,   2.7,   2.3,   0.0,   0.0, 100.0;  % Replay 7.0 s (with T_dec)
   100.0,  99.7,  99.7,  99.7,  47.7, 100.0   % Replay 8.0 s (with T_dec)
];

bA = bar(axA, 1:4, covData, 'grouped', 'BarWidth', 0.82);
for m = 1:6
    bA(m).FaceColor = cols{m};
    bA(m).EdgeColor = 'none';
end
% Highlight divider between Execution-Only Envelope and Complete-Budget Replay
plot(axA, [2.5, 2.5], [0, 132], '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.85, 'HandleVisibility', 'off');
text(axA, 1.5, 127, 'Execution-Only (no T_{dec})', 'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', 'FontSize', 7.3, 'Color', [0.22 0.22 0.22], 'FontAngle', 'italic');
text(axA, 3.5, 127, 'Complete Replay (with T_{dec})', 'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', 'FontSize', 7.3, 'Color', [0.22 0.22 0.22], 'FontAngle', 'italic');

% Annotate ALL bar values vertically above each bar (zero information loss & zero collision)
for r = 1:4
    for m = 1:6
        xp = bA(m).XEndPoints(r);
        yp = covData(r, m);
        if yp == 100
            lbl = '100';
        elseif yp == 0
            lbl = '0';
        else
            lbl = sprintf('%.1f', yp);
        end
        if m == 1
            tCol = cNavy; tWt = 'bold';
        else
            tCol = [0.28 0.28 0.28]; tWt = 'normal';
        end
        text(axA, xp, yp + 2.0, lbl, 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', 'Rotation', 90, ...
            'FontName', 'Times New Roman', 'FontSize', 5.8, 'FontWeight', tWt, 'Color', tCol);
    end
end

set(axA, 'XTick', 1:4, 'XTickLabel', regimesA, 'XLim', [0.45, 4.55], 'YLim', [0, 136], ...
    'YTick', 0:25:100, 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', 8, ...
    'TickDir', 'out', 'LineWidth', 0.75, 'YGrid', 'on', 'GridAlpha', 0.15, 'GridLineStyle', ':');
plot(axA, 0.45, 136, '^', 'MarkerSize', 3.6, 'MarkerFaceColor', [0.15 0.15 0.15], ...
    'MarkerEdgeColor', [0.15 0.15 0.15], 'Clipping', 'off', 'HandleVisibility', 'off');
ylabel(axA, 'Coverage / DSR (%)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
xlabel(axA, '(a) S8 Coverage and Replay DSR (300 run-slots)', 'FontName', 'Times New Roman', 'FontSize', 8.2);

% Panel (b): Conditional Median Energy (J) at Cap 4.5 s, Replay 8.0 s, Replay 10.0 s
axB = axes('Parent', f2, 'Units', 'normalized', 'Position', [0.555 0.18 0.42 0.66]);
hold(axB, 'on');

regimesB = {'Cap 4.5 s', 'Replay 8.0 s', 'Replay 10.0 s'};
engData = [
    228.3, 234.9, 236.2, 236.4, 248.8, 249.3;  % Cap 4.5 s
    225.1, 232.7, 233.3, 234.5, 248.7, 225.4;  % Replay 8.0 s
    211.2, 218.0, 222.1, 226.4, 210.3, 225.4   % Replay 10.0 s
];

bB = bar(axB, 1:3, engData, 'grouped', 'BarWidth', 0.80, 'BaseValue', 200);
for m = 1:6
    bB(m).FaceColor = cols{m};
    bB(m).EdgeColor = 'none';
end

% Annotate ALL bar values vertically above each bar (zero horizontal collision)
for r = 1:3
    for m = 1:6
        xp = bB(m).XEndPoints(r);
        yp = engData(r, m);
        if m == 1
            tCol = cNavy; tWt = 'bold';
        else
            tCol = [0.28 0.28 0.28]; tWt = 'normal';
        end
        text(axB, xp, yp + 1.2, sprintf('%.1f', yp), 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', 'Rotation', 90, ...
            'FontName', 'Times New Roman', 'FontSize', 6.0, 'FontWeight', tWt, 'Color', tCol);
    end
end

set(axB, 'XTick', 1:3, 'XTickLabel', regimesB, 'XLim', [0.45, 3.55], 'YLim', [200, 272], ...
    'YTick', 200:10:260, 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', 8, ...
    'TickDir', 'out', 'LineWidth', 0.75, 'YGrid', 'on', 'GridAlpha', 0.15, 'GridLineStyle', ':');
plot(axB, 0.45, 272, '^', 'MarkerSize', 3.6, 'MarkerFaceColor', [0.15 0.15 0.15], ...
    'MarkerEdgeColor', [0.15 0.15 0.15], 'Clipping', 'off', 'HandleVisibility', 'off');
ylabel(axB, 'Median Energy E (J)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
xlabel(axB, '(b) Conditional Median Energy (lower is better)', 'FontName', 'Times New Roman', 'FontSize', 8.2);

% Shared top horizontal legend
lg2 = legend(axA, bA, methods, 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 7.8);
lg2.Position = [0.12, 0.895, 0.78, 0.08];

set(f2, 'PaperUnits', 'inches', 'PaperSize', [7.16 2.65], 'PaperPosition', [0 0 7.16 2.65]);
print(f2, fullfile(outDir, 'Fig_S8_Envelope_Replay.pdf'), '-dpdf', '-painters');
print(f2, fullfile(outDir, 'Fig_S8_Envelope_Replay.png'), '-dpng', '-r300');
close(f2);

fprintf('Saved both bar figures to %s\n', outDir);
