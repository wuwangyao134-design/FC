function problem = CreateFogProblem(scenario_config, problem_base)
    problem = problem_base;
    problem.nTerminals = scenario_config{1};
    problem.nFogNodes = scenario_config{2};
    problem.area = [0 scenario_config{3}; 0 scenario_config{4}];
    
    term_x_coords = problem.area(1,1) + (problem.area(1,2) - problem.area(1,1)) .* rand(problem.nTerminals, 1);
    term_y_coords = problem.area(2,1) + (problem.area(2,2) - problem.area(2,1)) .* rand(problem.nTerminals, 1);
    problem.terminalProperties.positions = [term_x_coords, term_y_coords];
    problem.terminalProperties.Pt_dbm = linspace(10, 15, problem.nTerminals); 
    problem.terminalProperties.fc = repmat(3.5e9, 1, problem.nTerminals); 
    
    problem.fogNodeProperties.cpu_cycle_rate = linspace(2e9, 5e9, problem.nFogNodes); 
    x_coords = problem.area(1,1) + (problem.area(1,2) - problem.area(1,1)) .* rand(problem.nFogNodes, 1);
    y_coords = problem.area(2,1) + (problem.area(2,2) - problem.area(2,1)) .* rand(problem.nFogNodes, 1);
    problem.initial_fog_positions_matrix = [x_coords, y_coords];
    problem.initial_fog_deployment_flat = reshape(problem.initial_fog_positions_matrix', 1, []);
    
    problem = configurePeriodicWorkload(problem, 1000+problem.nTerminals);
    problem.bounds.bandwidth = terminalBandwidthBounds(problem.nTerminals);
end
