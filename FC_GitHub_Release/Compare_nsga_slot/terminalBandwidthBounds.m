function bounds = terminalBandwidthBounds(nTerminals)
% Per-active-terminal bandwidth limits in Hz (Table III).
    bounds = repmat([0.1e6; 10e6], 1, nTerminals);
end
