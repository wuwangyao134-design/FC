function bounds = fogDeploymentBounds(problem)
    if isfield(problem,'fixedDeployment')
        bounds = repmat(problem.fixedDeployment,2,1);
    else
        bounds = repmat(problem.area',1,problem.nFogNodes);
    end
end
