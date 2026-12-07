function problem = make_micro_problem(taskSizes, Btot, Tslot)
% Fixed 2x2 micro-instance aligned with the revised M4 model:
% InF-DH channel, radio transmission energy, kappa computation energy.
% The deployment is fixed, so the channel link table is deterministic.
% Optional arguments let the caller tune the deadline-active regime.

if nargin < 1 || isempty(taskSizes), taskSizes = [0.5e6 0.8e6]; end
if nargin < 2 || isempty(Btot), Btot = 10e6; end
if nargin < 3 || isempty(Tslot), Tslot = 5; end

problem = struct();
problem.nTerminals = 2;
problem.nFogNodes = 2;
problem.area = [0 10; 0 10];
problem.Tslot = Tslot;
problem.systemTotalBandwidth = Btot;
problem.nObj = 2;
problem.objFunc = @EvaluateParticle;
problem.searchDeployment = false;

problem.terminalProperties.positions = [2 2; 8 8];
problem.terminalProperties.Pt_dbm = [10 15];
problem.terminalProperties.fc = [3.5e9 3.5e9];
problem.terminalProperties.task_sizes = taskSizes;

problem.fogNodeProperties.cpu_cycle_rate = [5e9 5e9];
problem.initial_fog_positions_matrix = [3 3; 7 7];
problem.initial_fog_deployment_flat = reshape(problem.initial_fog_positions_matrix', 1, []);
problem.fixedDeployment = problem.initial_fog_deployment_flat;

problem.bounds.bandwidth = terminalBandwidthBounds(problem.nTerminals);

% Same radio / energy model as configurePeriodicWorkload (M4).
ptDbm = problem.terminalProperties.Pt_dbm;
problem.radio.uplinkWatts = 0.46 + 0.0036 * 10.^(ptDbm/10);
problem.radio.connectedWatts = 0.2526;
problem.radio.uplinkShare = 1;
problem.radio.fnJoulesPerBit = 0.1e-6;
problem.radio.energyModel = 'kappa';
problem.radio.kappa = 1e-28;
problem.cyclesPerBit = 1000;
problem.energyModel = 'kappa';
problem.kappa = 1e-28;

% Fixed InF-DH realization; also builds problem.fixedFactoryLinks.
problem = configureFactoryChannel(problem, 24680);
end
