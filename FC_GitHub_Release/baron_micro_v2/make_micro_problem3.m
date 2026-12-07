function problem = make_micro_problem3(taskSizes, cpus, Tslot)
% Fixed 3x3 micro-instance aligned with the revised M4 model.
% One-to-one permutations only: same-node assignments are excluded by the
% service-time bound (see test_v3_feasibility.m).

if nargin < 1 || isempty(taskSizes), taskSizes = [0.7e6 0.7e6 1.0e6]; end
if nargin < 2 || isempty(cpus), cpus = [4e9 4.5e9 5e9]; end
if nargin < 3 || isempty(Tslot), Tslot = 0.28; end

problem = struct();
problem.nTerminals = 3;
problem.nFogNodes = 3;
problem.area = [0 10; 0 10];
problem.Tslot = Tslot;
problem.systemTotalBandwidth = 15e6;
problem.nObj = 2;
problem.objFunc = @EvaluateParticle;
problem.searchDeployment = false;

problem.terminalProperties.positions = [2 2; 5 8; 8 3];
problem.terminalProperties.Pt_dbm = [10 12 14];
problem.terminalProperties.fc = [3.5e9 3.5e9 3.5e9];
problem.terminalProperties.task_sizes = taskSizes;

problem.fogNodeProperties.cpu_cycle_rate = cpus;
problem.initial_fog_positions_matrix = [3 3; 7 7; 8 2];
problem.initial_fog_deployment_flat = reshape(problem.initial_fog_positions_matrix', 1, []);
problem.fixedDeployment = problem.initial_fog_deployment_flat;

problem.bounds.bandwidth = terminalBandwidthBounds(problem.nTerminals);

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

problem = configureFactoryChannel(problem, 13579);
end
