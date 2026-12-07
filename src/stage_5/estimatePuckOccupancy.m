
function occupancy = estimatePuckOccupancy( ...
    S, arenaRadius, puckRadius, projectileRadius, ...
    arrivalTimeRange, timeSampleStep, gridStep, ...
    timeBinWidth, gravityAlongSlope)
%ESTIMATEPUCKOCCUPANCY Estimate time-dependent puck occupancy.
%
% Estimates the fraction of sampled arrival times at which at least
% one puck would collide with a projectile impacting at each grid cell.
%
% Inputs:
%   S                 - Synchronized multi-puck simulation history
%   arenaRadius       - Arena radius [m]
%   puckRadius        - Puck radius [m]
%   projectileRadius  - Projectile radius [m]
%   arrivalTimeRange  - [start,end] projectile arrival times [s]
%   timeSampleStep    - Temporal sampling interval [s]
%   gridStep          - Spatial grid spacing [m]
%   timeBinWidth      - Width of temporal occupancy windows [s]
%
% Assumptions:
%   - Flat podium.
%   - Puck and projectile centers are offset from the surface by
%     their respective physical radii.
%   - Puck positions are reconstructed using scenarioCStateAtTime.
%
% Outputs:
%   occupancy.uGrid
%   occupancy.vGrid
%   occupancy.overallProbability
%   occupancy.probabilityByTimeBin
%   occupancy.timeBinEdges
%   occupancy.sampleTimes
%   occupancy.sampleCountByTimeBin
%   occupancy.maxProbabilityByTimeBin
%   occupancy.bestLocationByTimeBin
%   occupancy.planarCollisionRadius

    %% 1. Validate inputs

    if nargin < 9 || isempty(gravityAlongSlope)
        gravityAlongSlope = 0;
    end

    validateattributes(arenaRadius, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(puckRadius, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(projectileRadius, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(arrivalTimeRange, {'numeric'}, ...
        {'real','finite','vector','numel',2});

    validateattributes(timeSampleStep, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(gridStep, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(timeBinWidth, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    if arrivalTimeRange(2) <= arrivalTimeRange(1)
        error('Invalid arrival-time interval.');
    end

    requiredFields = {'t','X','Y','VX','VY'};

    for k = 1:numel(requiredFields)
        if ~isfield(S,requiredFields{k})
            error('Missing simulation field S.%s.',requiredFields{k});
        end
    end

    arrivalTimeRange = arrivalTimeRange(:).';

    if arrivalTimeRange(1) < S.t(1) || ...
            arrivalTimeRange(2) > S.t(end)

        error(['Requested arrival-time interval [%.3f, %.3f] ' ...
            'exceeds simulation coverage [%.3f, %.3f].'], ...
            arrivalTimeRange(1),arrivalTimeRange(2), ...
            S.t(1),S.t(end));

    end

    %% 2. Determine effective projectile collision footprint

    % Both centers lie above the podium by their respective radii.
    % evaluateShot uses a 3D collision test. This is its exact
    % circular footprint when projected onto the flat podium.

    combinedRadius = projectileRadius+puckRadius;

    normalSeparation = abs(puckRadius-projectileRadius);

    planarCollisionRadius = sqrt( ...
        combinedRadius^2-normalSeparation^2);

    % Equivalent expression:
    % planarCollisionRadius = 2*sqrt(projectileRadius*puckRadius);

    %% 3. Generate uniformly spaced arrival-time samples

    sampleTimes = ...
        (arrivalTimeRange(1):timeSampleStep:arrivalTimeRange(2)).';

    if sampleTimes(end) < arrivalTimeRange(2)-1e-10
        sampleTimes(end+1,1) = arrivalTimeRange(2);
    end

    nTimes = numel(sampleTimes);

    %% 4. Reconstruct all puck positions

    % scenarioCStateAtTime preserves the time and puck dimensions:
    % state.x and state.y are nTimes-by-nPucks matrices.
    %
    % We only need local coordinates for the occupancy calculation.

    state = scenarioCStateAtTime( ...
        S, sampleTimes, arenaRadius, puckRadius, ...
        gravityAlongSlope, [0; 0; 0], 0, 0);

    localX = state.x;
    localY = state.y;

    nPucks = size(localX,2);

    %% 5. Construct spatial impact grid

    maximumImpactRadius = arenaRadius-projectileRadius;

    uGrid = -maximumImpactRadius:gridStep:maximumImpactRadius;
    vGrid = -maximumImpactRadius:gridStep:maximumImpactRadius;

    [U,V] = meshgrid(uGrid,vGrid);

    insideArena = hypot(U,V) <= maximumImpactRadius;

    nU = numel(uGrid);
    nV = numel(vGrid);

    %% 6. Construct temporal bins

    timeBinEdges = ...
        arrivalTimeRange(1):timeBinWidth:arrivalTimeRange(2);

    if timeBinEdges(end) < arrivalTimeRange(2)-1e-10
        timeBinEdges(end+1) = arrivalTimeRange(2);
    end

    nBins = numel(timeBinEdges)-1;

    binIndex = floor( ...
        (sampleTimes-arrivalTimeRange(1))/timeBinWidth)+1;

    binIndex = min(max(binIndex,1),nBins);

    sampleCountByTimeBin = accumarray( ...
        binIndex,1,[nBins,1]);

    %% 7. Accumulate occupancy

    % Each entry counts the number of sampled times at which at least
    % one puck overlaps the projectile footprint at that grid point.
    %
    % Multiple pucks occupying the same region still count as one
    % occupied time sample.

    occupancyCounts = zeros(nV,nU,nBins,'uint32');

    for q = 1:nTimes

        occupiedAtTime = false(nV,nU);

        %% 7A. Add the collision footprint of every puck

        for i = 1:nPucks

            x = localX(q,i);
            y = localY(q,i);

            radius = planarCollisionRadius;

            % Restrict calculations to the footprint bounding box.
            colFirst = max(1, ...
                floor((x-radius-uGrid(1))/gridStep)+1);

            colLast = min(nU, ...
                ceil((x+radius-uGrid(1))/gridStep)+1);

            rowFirst = max(1, ...
                floor((y-radius-vGrid(1))/gridStep)+1);

            rowLast = min(nV, ...
                ceil((y+radius-vGrid(1))/gridStep)+1);

            if colFirst > colLast || rowFirst > rowLast
                continue;
            end

            [localU,localV] = meshgrid( ...
                uGrid(colFirst:colLast), ...
                vGrid(rowFirst:rowLast));

            localMask = ...
                (localU-x).^2+(localV-y).^2 <= radius^2;

            currentRegion = occupiedAtTime( ...
                rowFirst:rowLast,colFirst:colLast);

            occupiedAtTime( ...
                rowFirst:rowLast,colFirst:colLast) = ...
                currentRegion | localMask;

        end

        %% 7B. Exclude impact locations outside the usable arena

        occupiedAtTime = occupiedAtTime & insideArena;

        %% 7C. Accumulate the current temporal sample

        b = binIndex(q);

        occupancyCounts(:,:,b) = ...
            occupancyCounts(:,:,b)+uint32(occupiedAtTime);

    end

    %% 8. Calculate occupancy probabilities

    probabilityByTimeBin = NaN(nV,nU,nBins);

    for b = 1:nBins

        if sampleCountByTimeBin(b) == 0
            continue;
        end

        currentProbability = ...
            double(occupancyCounts(:,:,b))/ ...
            sampleCountByTimeBin(b);

        currentProbability(~insideArena) = NaN;

        probabilityByTimeBin(:,:,b) = currentProbability;

    end

    overallCounts = sum(double(occupancyCounts),3);

    overallProbability = overallCounts/nTimes;

    overallProbability(~insideArena) = NaN;

    %% 9. Find highest-occupancy location in each time bin

    maxProbabilityByTimeBin = NaN(nBins,1);

    bestLocationByTimeBin = NaN(nBins,2);

    validRows = find(insideArena);

    for b = 1:nBins

        currentProbability = probabilityByTimeBin(:,:,b);

        values = currentProbability(validRows);

        if isempty(values) || all(~isfinite(values))
            continue;
        end

        [maxProbability,index] = max(values);

        linearIndex = validRows(index);

        [row,col] = ind2sub([nV,nU],linearIndex);

        maxProbabilityByTimeBin(b) = maxProbability;

        bestLocationByTimeBin(b,:) = ...
            [uGrid(col),vGrid(row)];

    end

    %% 10. Find overall highest-occupancy location

    overallForSearch = overallProbability;
    overallForSearch(~isfinite(overallForSearch)) = -Inf;

    [maxOverall,linearIndex] = max(overallForSearch(:));

    [bestRow,bestCol] = ind2sub( ...
        size(overallProbability),linearIndex);

    bestOverallLocation = [
        uGrid(bestCol),vGrid(bestRow)];

    %% 11. Assemble output

    occupancy = struct();

    occupancy.uGrid = uGrid;
    occupancy.vGrid = vGrid;

    occupancy.U = U;
    occupancy.V = V;

    occupancy.insideArena = insideArena;

    occupancy.overallProbability = overallProbability;

    occupancy.probabilityByTimeBin = ...
        probabilityByTimeBin;

    occupancy.occupancyCounts = occupancyCounts;

    occupancy.timeBinEdges = timeBinEdges;

    occupancy.sampleTimes = sampleTimes;

    occupancy.sampleCountByTimeBin = sampleCountByTimeBin;

    occupancy.maxProbabilityByTimeBin = ...
        maxProbabilityByTimeBin;

    occupancy.bestLocationByTimeBin = ...
        bestLocationByTimeBin;

    occupancy.maxOverallProbability = maxOverall;

    occupancy.bestOverallLocation = bestOverallLocation;

    occupancy.planarCollisionRadius = planarCollisionRadius;

    occupancy.combinedCollisionRadius = combinedRadius;

    occupancy.timeSampleStep = timeSampleStep;
    occupancy.gridStep = gridStep;

    occupancy.numPucks = nPucks;
    occupancy.numTimeSamples = nTimes;

    occupancy.arrivalTimeRange = arrivalTimeRange;

end
