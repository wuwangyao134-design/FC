function problem = configurePeriodicWorkload(problem, mixSeed)
% Each node releases a new waveform of the same size every five seconds.
% Payload encoding and sensor mix are simulation assumptions.
    n = problem.nTerminals;
    stream = RandStream('mt19937ar','Seed',mixSeed);
    % Equal counts when possible; allocate any remainder without favoring V1.
    groups = [repmat(1:4,1,floor(n/4)), randperm(stream,4,mod(n,4))];
    groups = groups(randperm(stream,n));
    ids = ["V1","V2","I1","I2"];
    types = ["bearing vibration","bearing vibration","motor current","motor current"];
    rates = [25600,25600,50000,50000];
    lengths = [32768,32768,12500,25000];
    channels = [1,2,1,1];
    profile.profileId = ids(groups);
    profile.type = types(groups);
    profile.sampleRateHz = rates(groups);
    profile.samplesPerChannel = lengths(groups);
    profile.channels = channels(groups);
    profile.bitsPerSample = 16;
    profile.mixSeed = mixSeed;
    profile.payloadBits = profile.channels .* profile.samplesPerChannel * profile.bitsPerSample;
    problem.workload = profile;
    problem.terminalProperties.task_sizes = profile.payloadBits;
    % RG255C n78 fit over the modeled 10--15 dBm range, fixed device mode.
    ptDbm = problem.terminalProperties.Pt_dbm;
    assert(all(ptDbm >= 10 & ptDbm <= 15),'RF power outside the calibrated operating range.');
    problem.radio.uplinkWatts = 0.46 + 0.0036*10.^(ptDbm/10);
    problem.radio.connectedWatts = 0.2526;
    problem.radio.uplinkShare = 1;
    problem.radio.fnJoulesPerBit = 0.1e-6;   % constant model (comparison only)
    % MAIN SETTING (frozen 2026-11-27): E_comp = kappa * f_j^2 * C_i
    %   kappa = 1e-28   effective switched capacitance (Mao et al., JSAC 2016)
    %   cycles/bit = 1000  MEC benchmark intensity
    % At 1 GHz this model equals the legacy coefficient of 0.1 uJ/bit.
    % Sensitivity only (do not change the main setting):
    %   kappa in {0.5, 2, 5}e-28; cyclesPerBit = 100.
    problem.radio.energyModel = 'kappa';      % 'kappa' | 'constant'
    problem.radio.kappa = 1e-28;
    problem.cyclesPerBit = 1000;
end
