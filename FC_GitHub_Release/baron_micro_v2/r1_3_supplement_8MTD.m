function r1_3_supplement_8MTD()
% R1-3 supplement, eight per-MTD figures (revised 2026-12-03):
% transmission energy vs bandwidth (left, log) for radio power
% 0.8/1.0/1.2 x P_ul, 20-channel mean +/- std at nominal power; completion
% time t_i (right, log) with the 5-s deadline and the 10-MHz upper bound.
% Also writes tableC_ecomp_by_MTD.csv (computation energy, which does not
% depend on bandwidth).
% Style follows Energy_MTD.mlx.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));
outdir = fullfile(v2dir,'r1_3_package');
supdir = fullfile(outdir,'supplement');
if ~exist(supdir,'dir'), mkdir(supdir); end

rng(1);
n = 20;
pos = 100*rand(n,2);
Pt = linspace(10,15,n);
tasks = (0.1 + 0.9*rand(1,n))*1e6;
fog = [50 50];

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
cpu = problem.fogNodeProperties.cpu_cycle_rate;
cpb = problem.cyclesPerBit;
kappa = problem.radio.kappa;

EcompRow = nan(8,numel([0.5 1 2 5]*1e-28));
Etr10 = nan(8,1);

for i = 1:8
    Et = nan(nCh, numel(B)); Ti = nan(nCh, numel(B));
    for s = 1:nCh
        p = configureFactoryChannel(problem, 24680+s);
        PL = p.fixedFactoryLinks.loss(i,1);
        prop = p.fixedFactoryLinks.propagation(i,1);
        for k = 1:numel(B)
            [Et(s,k), Ti(s,k)] = link_terms(B(k), Pt(i), tasks(i), PL, prop, ...
                p.radio.uplinkWatts(i), cpu, cpb);
        end
    end
    muE = mean(Et,1); sdE = std(Et,0,1); muT = mean(Ti,1);
    [~,iMin] = min(muE);
    Etr10(i) = muE(end);
    EcompRow(i,:) = [0.5 1 2 5]*1e-28 * cpu^2 * tasks(i)*cpb;

    fig = figure('Color','w','Units','inches','Position',[2 2 4.4 3.3]);
    set(fig,'ToolBar','none','MenuBar','none');
    yyaxis left;
    hold on; box on; grid on;
    leftH = gobjects(1,numel(scales));
    fill([B/1e6 fliplr(B/1e6)], [muE+sdE fliplr(muE-sdE)], ...
        [0.82 0.82 0.82], 'FaceAlpha', 0.6, 'EdgeColor','none', ...
        'HandleVisibility','off');
    for q = 1:numel(scales)
        leftH(q) = plot(B/1e6, scales(q)*muE, 'Color', colors(q,:), ...
            'LineStyle','-', 'Marker','none', 'LineWidth',1.6);
        plot(B(iMin)/1e6, scales(q)*muE(iMin), 'o', 'Color', colors(q,:), ...
            'MarkerFaceColor','w', 'MarkerSize',6);
    end
    set(gca,'YScale','log');
    ylabel('Transmission energy $E_{\mathrm{trans},i}$ (J)', 'Interpreter','latex');
    ylim([5e-4 1]);
    yticks([1e-3 1e-2 1e-1 1e0]);
    yticklabels({'$10^{-3}$','$10^{-2}$','$10^{-1}$','$10^{0}$'});

    yyaxis right;
    rightH = plot(B/1e6, muT, 'k--', 'LineStyle','--', ...
        'Marker','none', 'LineWidth',1.2);
    set(gca,'YScale','log');
    ylim([1e-2 1e1]);
    ylabel('$T_i$ (s)', 'Interpreter','latex');
    yline(5, 'k:', 'LineWidth',1.0);   % slot deadline
    xline(10, 'k--', 'LineWidth',1.0); % B_i,max

    set(gca,'XScale','log','FontSize',11,'TickLabelInterpreter','latex');
    xlim([0.1 12]);
    xticks([0.1 1 10]); xticklabels({'$10^{-1}$','$10^{0}$','$10^{1}$'});
    xlabel('Bandwidth $B_{i,m}$ (MHz)', 'Interpreter','latex');
    title(sprintf('(%s) MTD %d ($S_i = %.2f$ Mbit)', ...
        char('a'+i-1), i, tasks(i)/1e6), 'Interpreter','latex');
    labels = {'$0.8\,P_{\mathrm{ul}}$','$P_{\mathrm{ul}}$', ...
        '$1.2\,P_{\mathrm{ul}}$','$T_i$'};
    legend([leftH rightH], labels, 'Location','northeast', ...
        'Interpreter','latex', 'FontSize',7);
    set(gca,'Position',[0.15 0.15 0.62 0.72]);   % room for right-axis label/title
    exportgraphics(fig, fullfile(supdir,sprintf('newmodel_MTD%02d.png',i)), ...
        'Resolution',600);
    exportgraphics(fig, fullfile(supdir,sprintf('newmodel_MTD%02d.pdf',i)), ...
        'ContentType','vector');
    close(fig);

    fprintf(['MTD %d: S=%.2f Mbit Pt=%.1f dBm | E_tr 0.1MHz %.4f J -> ' ...
        '10MHz %.5f J (x%.0f) | 20ch sd@10MHz %.1f%% | t_i %.3f->%.3f s\n'], ...
        i, tasks(i)/1e6, Pt(i), muE(1), muE(end), muE(1)/muE(end), ...
        100*sdE(end)/muE(end), muT(1), muT(end));
end

% Table C: computation energy per MTD (bandwidth-independent)
fid = fopen(fullfile(outdir,'tableC_ecomp_by_MTD.csv'),'w');
fprintf(fid,['MTD,S_Mbit,Pt_dBm,f_GHz,E_comp_k0.5_J,E_comp_k1_J,' ...
    'E_comp_k2_J,E_comp_k5_J,E_tr_10MHz_J,E_comp_k1_over_E_tr\n']);
kaps = [0.5 1 2 5]*1e-28;
for i = 1:8
    fprintf(fid,'%d,%.3f,%.2f,%.2f,%.4f,%.4f,%.4f,%.4f,%.5f,%.1f\n', ...
        i, tasks(i)/1e6, Pt(i), cpu/1e9, EcompRow(i,1), EcompRow(i,2), ...
        EcompRow(i,3), EcompRow(i,4), Etr10(i), EcompRow(i,2)/Etr10(i));
end
fclose(fid);
fprintf('Saved 8 revised-model figures to %s\n', supdir);
fprintf('Saved tableC_ecomp_by_MTD.csv to %s\n', outdir);
end

function [E, t] = link_terms(B, Pt, task, PL, prop, uplinkW, cpu, cpb)
noise = -174 + 10*log10(B) + 5;
snr = 10^((Pt-PL-noise)/10);
cap = B*log2(1+snr);
T = task/cap;
E = uplinkW*T;
t = T + prop + task*cpb/cpu;
end
