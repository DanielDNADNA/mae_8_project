function result = evaluateEnsembleHitProbability( ...
    ensemble,targetUV,arrivalTime, ...
    projectileRadius,puckRadius,realizationIndices)
%EVALUATEENSEMBLEHITPROBABILITY
% Estimate the probability of a projectile-puck collision at a
% specified local podium position and exact arrival time.
%
% Uses independent puck-system realizations.
%
% Inputs:
%   ensemble             - Output from runPuckOccupancyEnsemble
%   targetUV             - [u,v] projectile impact location
%   arrivalTime          - Projectile arrival time [s]
%   projectileRadius     - Projectile radius [m]
%   puckRadius           - Puck radius [m]
%   realizationIndices   - Optional subset of realizations
%
% Assumes puck and projectile centers are offset from the flat podium
% by their respective physical radii.

    %% 1. Validate inputs

    validateattributes(targetUV,{'numeric'}, ...
        {'real','finite','vector','numel',2});

    validateattributes(arrivalTime,{'numeric'}, ...
        {'real','finite','scalar'});

    validateattributes(projectileRadius,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(puckRadius,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    if ~isfield(ensemble,'sampledPuckPositions') || ...
            ~isfield(ensemble,'stateSampleTimes')

        error('Ensemble does not contain time-resolved position data.');

    end

    positions = ensemble.sampledPuckPositions;
    sampleTimes = ensemble.stateSampleTimes(:);

    nRealizations = size(positions,4);

    if nargin < 6 || isempty(realizationIndices)

        realizationIndices = 1:nRealizations;

    end

    validateattributes(realizationIndices,{'numeric'}, ...
        {'real','finite','vector','integer','positive'});

    realizationIndices = realizationIndices(:).';

    if any(realizationIndices > nRealizations) || ...
            numel(unique(realizationIndices)) ~= ...
            numel(realizationIndices)

        error('Invalid realization indices.');

    end

    if arrivalTime < sampleTimes(1) || ...
            arrivalTime > sampleTimes(end)

        error('Arrival time exceeds stored position coverage.');

    end

    %% 2. Calculate exact planar collision radius

    combinedRadius = projectileRadius+puckRadius;

    normalSeparation = abs(puckRadius-projectileRadius);

    planarCollisionRadius = sqrt( ...
        combinedRadius^2-normalSeparation^2);

    %% 3. Query every realization at the exact arrival time

    n = numel(realizationIndices);

    hitByRealization = false(n,1);

    nearestDistance = NaN(n,1);

    nearestPuckIndex = NaN(n,1);

    for k = 1:n

        r = realizationIndices(k);

        % Extract native-resolution histories.
        xHistory = double(positions(:,:,1,r));
        yHistory = double(positions(:,:,2,r));

        % Interpolate all puck positions to the exact arrival time.
        x = interp1(sampleTimes,xHistory,arrivalTime,'linear');
        y = interp1(sampleTimes,yHistory,arrivalTime,'linear');

        % Planar distance from projectile impact location.
        distances = hypot( ...
            x-targetUV(1), ...
            y-targetUV(2));

        [nearestDistance(k),nearestPuckIndex(k)] = ...
            min(distances);

        % At least one puck must overlap the projectile footprint.
        hitByRealization(k) = ...
            nearestDistance(k) <= planarCollisionRadius;

    end

    %% 4. Calculate empirical probability

    hitCount = sum(hitByRealization);

    probability = hitCount/n;

    %% 5. Calculate Wilson 95% confidence interval

    % This is more useful than a normal approximation when the number
    % of realizations is small or the observed hit count is zero.

    z = 1.96;

    denominator = 1+z^2/n;

    center = ...
        (probability+z^2/(2*n))/denominator;

    halfWidth = ...
        z*sqrt( ...
            probability*(1-probability)/n + ...
            z^2/(4*n^2))/denominator;

    confidenceInterval = [ ...
        max(0,center-halfWidth), ...
        min(1,center+halfWidth)];

    %% 6. Assemble results

    result = struct();

    result.targetUV = targetUV(:).';

    result.arrivalTime = arrivalTime;

    result.numRealizations = n;

    result.hitCount = hitCount;

    result.hitProbability = probability;

    result.confidenceInterval95 = confidenceInterval;

    result.hitByRealization = hitByRealization;

    result.nearestDistanceByRealization = nearestDistance;

    result.nearestPuckIndexByRealization = nearestPuckIndex;

    result.meanNearestDistance = mean(nearestDistance);

    result.planarCollisionRadius = planarCollisionRadius;

    result.realizationIndices = realizationIndices;

    if isfield(ensemble,'realizationSeeds')

        result.realizationSeeds = ...
            ensemble.realizationSeeds(realizationIndices);

    end

end