function problem = configureFactoryChannel(problem, seed)
% Dense/high indoor factory, TR 38.901 Tables 7.2-4, 7.4.1-1 and 7.4.2-1.
% Hall 1 geometry: PIMRC 2024 operational automotive factory measurements.
    channel.model = 'InF-DH';
    channel.seed = seed;
    channel.frequencyGHz = 3.5;
    channel.fnHeight = 3.2;
    channel.terminalHeight = 1.75;
    channel.clutterHeight = 2.5;
    channel.clutterDensity = 0.57;
    channel.clutterSize = 2;
    channel.sfCorrelationMetres = 10;
    % Approximation: independent fields per terminal, evaluated at the FN.
    % Use the same spatial scale for the latent blockage field as for SF.
    stream = RandStream('mt19937ar','Seed',seed);
    modes = 32;
    channel.waveVectors = randn(stream,2,modes) ./ ...
        (max(abs(randn(stream,1,modes)),eps) * channel.sfCorrelationMetres);
    channel.cosCoeff = randn(stream,problem.nTerminals,modes,2) / sqrt(modes);
    channel.sinCoeff = randn(stream,problem.nTerminals,modes,2) / sqrt(modes);
    problem.factoryChannel = channel;
    problem.terminalProperties.fc = repmat(channel.frequencyGHz*1e9,1,problem.nTerminals);

    % Two observed features per terminal at its nearest initial FN for MODDPG.
    xy = problem.terminalProperties.positions;
    sites = problem.initial_fog_positions_matrix;
    if isfield(problem,'fixedDeployment')
        % Rebuild from the current realization on every call. The table is
        % held by this problem and shared by all algorithms in the run.
        fogXY = reshape(problem.fixedDeployment,2,[])';
        links.loss = zeros(size(xy,1),size(fogXY,1));
        links.propagation = zeros(size(links.loss));
        links.inRange = false(size(links.loss));
        for m = 1:size(fogXY,1)
            selected = repmat(fogXY(m,:),size(xy,1),1);
            [loss, distance, inRange] = factoryLinkLoss(channel,xy,selected);
            links.loss(:,m) = loss(:);
            links.propagation(:,m) = distance(:) / 299792458;
            links.inRange(:,m) = inRange(:);
        end
        links.fogXY = fogXY;
        links.terminalXY = xy;
        links.channel = channel;
        problem.fixedFactoryLinks = links;
    elseif isfield(problem,'fixedFactoryLinks')
        problem = rmfield(problem,'fixedFactoryLinks');
    end
    [~,nearest] = min((xy(:,1)-sites(:,1)').^2 + (xy(:,2)-sites(:,2)').^2,[],2);
    [loss,~,~,los] = factoryLinkLoss(channel,xy,sites(nearest,:));
    problem.anchorLossDb = loss;
    problem.anchorLos = los;
end
