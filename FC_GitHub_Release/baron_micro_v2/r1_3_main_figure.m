function r1_3_main_figure()
% R1-3 main-text Fig. 3 (revised 2026-12-03):
% transmission energy vs per-terminal bandwidth under the revised radio model.
% Left axis: E_trans of one representative MTD, mean over 20 InF-DH
% realizations, for uplink module power 0.8/1.0/1.2 x P_ul; shaded band is
% +/- std over the 20 channels at nominal power. Right axis: completion time
% t_i of that terminal (transmission + propagation + service); dotted line is
% the 5-s slot deadline, dashed vertical is B_i,max = 10 MHz.
% Computation energy is NOT plotted here (it does not depend on bandwidth);
% it is reported in Table B and tableC_ecomp_by_MTD.csv.
% Style follows Energy_MTD.mlx: 11 pt, LaTeX, log axes, open-circle minima,
% 600 dpi.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));
outdir = fullfile(v2dir,'r1_3_package');
if ~exist(outdir,'dir'), mkdir(outdir); end

% Representative MTD from the old Energy_MTD setup, calibrated Pt range.
rng(1);
n = 20;
pos = 100*rand(n,2);
Pt = linspace(10,15,n);
tasks = (0.1 + 0.9*rand(1,n))*1e6;
fog = [50 50];
i = 1;

problem = struct();
problem.nTerminals = n; problem.nFogNodes = 1;
problem.area = [0 100; 0 100]; problem.Tslot = 5;
problem.systemTotalBandwidth = 225e6; problem.nObj = 2;
problem.objFunc = @EvaluateParticle; problem.searchDeployment = false;
problem.terminalProperties.positions = pos;
problem.terminalProperties.Pt_dbm = Pt;
problem.terminalProperties.task_sizes = tasks;
problem.fogNodeProperties.cpu_cycle_rate = 5e9;
problem.initial_fog_positions_matrix = fog;
problem.initial_fog_deployment_flat = fog; problem.fixedDeployment = fog;
problem.bounds.bandwidth = terminalBandwidthBounds(n);
problem.radio.uplinkWatts = 0.46 + 0.0036*10.^(Pt/10);
problem.radio.connectedWatts = 0.2526;
problem.radio.uplinkShare = 1;
problem.radio.energyModel = 'kappa'; problem.radio.kappa = 1e-28;
problem.cyclesPerBit = 1000; problem.energyModel = 'kappa'; problem.kappa = 1e-28;

scales = [0.8 1.0 1.2];
colors = [0 0.35 0.85; 0.85 0.10 0.10; 0.10 0.65 0.30];
B = logspace(log10(0.1e6), 7, 150);
nCh = 20;
Et = nan(nCh, numel(B)); Ti = nan(nCh, numel(B));
for s = 1:nCh
    p = configureFactoryChannel(problem, 24680+s);
    PL = p.fixedFactoryLinks.loss(i,1);
    prop = p.fixedFactoryLinks.propagation(i,1);
    for k = 1:numel(B)
        [Et(s,k), Ti(s,k)] = link_terms(B(k), Pt(i), tasks(i), PL, prop, ...
            p.radio.uplinkWatts(i), ...
            p.fogNodeProperties.cpu_cycle_rate, p.cyclesPerBit);
    end
end
muE = mean(Et,1); sdE = std(Et,0,1);
muT = mean(Ti,1);

[~,iMin] = min(muE);

fig = figure('Color','w','Units','inches','Position',[2 2 5.0 3.5]);
set(fig,'ToolBar','none','MenuBar','none');
yyaxis left;
hold on; box on; grid on;
h = gobjects(1,numel(scales));
fill([B/1e6 fliplr(B/1e6)], [muE+sdE fliplr(muE-sdE)], ...
    [0.82 0.82 0.82], 'FaceAlpha', 0.6, 'EdgeColor','none', ...
    'HandleVisibility','off');
for q = 1:numel(scales)
    h(q) = plot(B/1e6, scales(q)*muE, 'Color', colors(q,:), ...
        'LineStyle','-', 'Marker','none', 'LineWidth',1.6);
    plot(B(iMin)/1e6, scales(q)*muE(iMin), 'o', 'Color', colors(q,:), ...
        'MarkerFaceColor','w', 'MarkerSize',6);
end
set(gca,'YScale','log');
ylabel('Transmission energy $E_{\mathrm{trans},i}$ (J)', 'Interpreter','latex');
ylim([2e-3 1]);
yticks([1e-3 1e-2 1e-1 1e0]);
yticklabels({'$10^{-3}$','$10^{-2}$','$10^{-1}$','$10^{0}$'});

yyaxis right;
rightH = plot(B/1e6, muT, 'k--', 'LineStyle','--', ...
    'Marker','none', 'LineWidth',1.2);
set(gca,'YScale','log');
ylim([1e-2 1e1]);
ylabel('$T_i$ (s)', 'Interpreter','latex');
yline(5, 'k:', 'LineWidth',1.0);
xline(10, 'k--', 'LineWidth',1.0);

set(gca,'XScale','log','FontSize',11,'TickLabelInterpreter','latex');
xlim([0.1 12]);
xticks([0.1 1 10]);
xticklabels({'$10^{-1}$','$10^{0}$','$10^{1}$'});
xlabel('Bandwidth $B_{i,m}$ (MHz)', 'Interpreter','latex');
title(sprintf('MTD %d ($S_i = %.2f$ Mbit, $P_{t,i} = %.0f$ dBm)', ...
    i, tasks(i)/1e6, Pt(i)), 'Interpreter','latex');
labels = {'$0.8\,P_{\mathrm{ul}}$','$P_{\mathrm{ul}}$','$1.2\,P_{\mathrm{ul}}$','$T_i$'};
legend([h rightH], labels, 'Interpreter','latex', ...
    'Location','northeast', 'FontSize',7);

set(gca,'Position',[0.15 0.15 0.63 0.72]);   % room for right-axis label/title
exportgraphics(fig, fullfile(outdir,'r1_3_main_figure.png'), 'Resolution',600);
exportgraphics(fig, fullfile(outdir,'r1_3_main_figure.pdf'), 'ContentType','vector');

% ---- diagnostics ----
fprintf('Main figure: MTD %d, task %.3f Mbit, Pt %.1f dBm\n', ...
    i, tasks(i)/1e6, Pt(i));
fprintf('E_tr mean at 0.1 MHz = %.4f J, at 10 MHz = %.4f J (fall %.1fx)\n', ...
    muE(1), muE(end), muE(1)/muE(end));
fprintf('20-channel std at 10 MHz: %.4f J (%.1f%% of mean)\n', ...
    sdE(end), 100*sdE(end)/muE(end));
for q = 1:numel(scales)
    fprintf('  scale %.1f: min E_tr = %.5f J at %.1f MHz\n', ...
        scales(q), scales(q)*muE(iMin), B(iMin)/1e6);
end
fprintf('t_i at 0.1/10 MHz = %.3f/%.3f s; service floor %.3f s\n', ...
    muT(1), muT(end), tasks(i)*problem.cyclesPerBit/problem.fogNodeProperties.cpu_cycle_rate);
fprintf('E_comp at kappa=1e-28 = %.4f J (E_comp/E_tr@10MHz = %.1fx)\n', ...
    problem.radio.kappa*problem.fogNodeProperties.cpu_cycle_rate^2* ...
    tasks(i)*problem.cyclesPerBit, ...
    problem.radio.kappa*problem.fogNodeProperties.cpu_cycle_rate^2* ...
    tasks(i)*problem.cyclesPerBit/muE(end));
end

function [E, t] = link_terms(B, Pt, task, PL, prop, uplinkW, cpu, cpb)
noise = -174 + 10*log10(B) + 5;
snr = 10^((Pt-PL-noise)/10);
cap = B*log2(1+snr);
T = task/cap;
E = uplinkW*T;
t = T + prop + task*cpb/cpu;
end
