function [loss, distance3D, inRange, los, probability] = factoryLinkLoss(c, terminalXY, selectedFN)
% One selected FN coordinate per terminal, no random draws during scoring.
    horizontal = hypot(terminalXY(:,1)-selectedFN(:,1),terminalXY(:,2)-selectedFN(:,2))';
    dz = c.fnHeight-c.terminalHeight;
    distance3D = hypot(horizontal,dz);
    inRange = distance3D >= 1 & distance3D <= 600;
    scale = -c.clutterSize/log1p(-c.clutterDensity) * dz/(c.clutterHeight-c.terminalHeight);
    probability = exp(-horizontal/scale);
    phase = selectedFN * c.waveVectors;
    fields = sum(c.cosCoeff .* cos(phase) + c.sinCoeff .* sin(phase),2);
    los = 0.5*erfc(-fields(:,1,1)'/sqrt(2)) < probability;
    % Boundary values give a finite learning signal for rejected links only.
    ld = log10(min(600,max(1,distance3D)));
    lf = log10(c.frequencyGHz);
    clearLoss = 31.84 + 21.50*ld + 19*lf;
    blockedLoss = max(clearLoss,33.63 + 21.9*ld + 20*lf);
    loss = blockedLoss;
    loss(los) = clearLoss(los);
    loss = loss + 4*fields(:,1,2)'; % both DH states have 4 dB SF
end
