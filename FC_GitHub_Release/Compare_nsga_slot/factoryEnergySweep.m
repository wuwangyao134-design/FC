function sweep = factoryEnergySweep(bandwidthHz, seeds)
% Fig. 3 uplink energy in joules. Each seed fixes the channel over the sweep.
% Rows are bandwidths, columns are S1 terminals, pages are channel realizations.
    validateattributes(bandwidthHz, {'double'}, {'vector','nonempty','finite','>=',1e5,'<=',1e7});
    validateattributes(seeds, {'numeric'}, {'vector','nonempty','integer','nonnegative','<=',2^32-1});
    assert(numel(unique(seeds)) == numel(seeds), 'Channel seeds must be distinct.');
    B = bandwidthHz(:);
    previousRng = rng;
    cleanup = onCleanup(@() rng(previousRng));
    rng(100,'twister');
    setup = CreateFogProblem({20,1,100,100}, ...
        struct('Tslot',5,'systemTotalBandwidth',225e6));
    setup.initial_fog_positions_matrix = [50,50];
    setup.initial_fog_deployment_flat = [50,50];
    setup.fixedDeployment = [50,50];
    n = setup.nTerminals;

    candidates = repmat(struct('Position',struct('deployment',setup.fixedDeployment, ...
        'offloading',ones(1,n),'bandwidth',[])),numel(B),1);
    for k = 1:numel(B)
        candidates(k).Position.bandwidth = repmat(B(k),1,n);
    end

    energy = zeros(numel(B),n,numel(seeds));
    for r = 1:numel(seeds)
        p = configureFactoryChannel(setup,seeds(r));
        [~,energy(:,:,r)] = EvaluateParticle(candidates,p);
    end
    sweep = struct('BandwidthHz',B,'ChannelSeeds',seeds, ...
        'TaskBits',setup.terminalProperties.task_sizes, ...
        'EnergyJ',energy,'MeanJ',mean(energy,3), ...
        'StdJ',std(energy,0,3));
end
