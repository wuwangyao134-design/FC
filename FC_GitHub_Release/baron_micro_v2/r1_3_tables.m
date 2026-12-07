function r1_3_tables()
% R1-3 tables: parameter basis (A), association dependence (B),
% sensitivity summary (S). All values from controlled model evaluation.

v2dir = fileparts(mfilename('fullpath'));
project = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Compare_nsga_slot');
addpath(project); addpath(v2dir);
old = cd(v2dir); cleanup = onCleanup(@() cd(old));
outdir = fullfile(v2dir,'r1_3_package');
if ~exist(outdir,'dir'), mkdir(outdir); end

% Table A: parameters and basis
fid = fopen(fullfile(outdir,'tableA_parameters.csv'),'w');
fprintf(fid,'parameter,value,source_or_note\n');
fprintf(fid,'radio uplink power,0.46 + 0.0036*10^(Pt/10) W,RG255C n78 fit (configurePeriodicWorkload.m)\n');
fprintf(fid,'radio connected power,0.2526 W,RG255C n78 fit (configurePeriodicWorkload.m)\n');
fprintf(fid,'Pt range,10-15 dBm,calibrated operating range\n');
fprintf(fid,'computation energy,kappa*f^2*C,kappa=1e-28 (Mao et al. JSAC 2016)\n');
fprintf(fid,'cycles per bit,1000,MEC benchmark\n');
fprintf(fid,'legacy circuit coefficient,5e-6 W/Hz,legacy only; implies 0.5/5/50 W at 0.1/1/10 MHz\n');
fprintf(fid,'legacy computation,0.1 uJ/bit,legacy only; not used in main M4\n');
fclose(fid);

% 2x2 controlled instance for association/sensitivity
problem = make_micro_problem([5e6 8e6], 10e6, 5);
problem.fogNodeProperties.cpu_cycle_rate = [4e9 5e9];
off = [1 2];
b = [5e6 5e6];

fid = fopen(fullfile(outdir,'tableB_association.csv'),'w');
fprintf(fid,'offloading,E_comp_J,E_trans_J,E_total_J,Tmax_s\n');
for offs = {[1 2],[2 1],[1 1],[2 2]}
    [ec,et,e,t] = components(problem,b,offs{1});
    fprintf(fid,'[%d %d],%.4f,%.4f,%.4f,%.4f\n',offs{1}(1),offs{1}(2),ec,et,e,t);
end
fclose(fid);

fid = fopen(fullfile(outdir,'tableS_sensitivity.csv'),'w');
fprintf(fid,'parameter,value,E_comp_J,E_trans_J,E_total_J,Tmax_s\n');
for kap = [0.5 1 2 5]*1e-28
    p = problem; p.radio.kappa = kap; p.kappa = kap;
    [ec,et,e,t] = components(p,b,off);
    fprintf(fid,'kappa,%.1e,%.4f,%.4f,%.4f,%.4f\n',kap,ec,et,e,t);
end
for cpb = [100 1000 2000]
    p = problem; p.cyclesPerBit = cpb;
    [ec,et,e,t] = components(p,b,off);
    fprintf(fid,'cpb,%d,%.4f,%.4f,%.4f,%.4f\n',cpb,ec,et,e,t);
end
for sc = [0.8 1.0 1.2]
    p = problem;
    p.radio.uplinkWatts = sc*problem.radio.uplinkWatts;
    p.radio.connectedWatts = sc*problem.radio.connectedWatts;
    [ec,et,e,t] = components(p,b,off);
    fprintf(fid,'radio_scale,%.1f,%.4f,%.4f,%.4f,%.4f\n',sc,ec,et,e,t);
end
fclose(fid);

fprintf('Saved tables to %s\n',outdir);
end

function [ecomp, etrans, etotal, tmax] = components(problem, b, off)
links = problem.fixedFactoryLinks;
I = problem.nTerminals;
ecomp = 0; etrans = 0;
arrival = zeros(1,I); comp = zeros(1,I); fin = zeros(1,I);
for i = 1:I
    node = off(i); PL = links.loss(i,node); prop = links.propagation(i,node);
    noise = -174 + 10*log10(b(i)) + 5;
    snr = 10^((problem.terminalProperties.Pt_dbm(i)-PL-noise)/10);
    cap = b(i)*log2(1+snr);
    air = problem.terminalProperties.task_sizes(i)/cap;
    tTrans = air / problem.radio.uplinkShare;
    arrival(i) = tTrans + prop;
    etrans = etrans + problem.radio.uplinkWatts(i)*air + ...
        problem.radio.connectedWatts*(tTrans-air);
    cyc = problem.terminalProperties.task_sizes(i)*problem.cyclesPerBit;
    comp(i) = cyc / problem.fogNodeProperties.cpu_cycle_rate(node);
    ecomp = ecomp + problem.radio.kappa * problem.fogNodeProperties.cpu_cycle_rate(node)^2 * cyc;
end
for node = 1:problem.nFogNodes
    idx = find(off==node); if isempty(idx), continue; end
    [~,ord] = sort(arrival(idx)); idx = idx(ord); last=0;
    for j=1:numel(idx), st=max(arrival(idx(j)),last); fin(idx(j))=st+comp(idx(j)); last=fin(idx(j)); end
end
tmax = max(fin); etotal = ecomp + etrans;
end
