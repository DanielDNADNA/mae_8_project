
function [ensemble, diagnostics] = runPuckOccupancyEnsemble( ...
    cfg, numPucks, initializationMode, clusterRadius, ...
    additionalSeeds, baseHistory, baseSeed, baseDiagnostics, ...
    simulationEndTime, timeStep, puckObstacles, ...
    projectileRadius, arrivalTimeRange, ...
    timeSampleStep, gridStep, timeBinWidth)
%RUNPUCKOCCUPANCYENSEMBLE Estimate occupancy across independent
% multi-puck initial configurations.
%
% initializationMode:
%   "uniform"   - uniform area distribution across the arena
%   "clustered" - initialize additional pucks within clusterRadius
%                 of the prescribed initial position of puck 1
%
% baseHistory:
%   Optional existing simulation history. It is counted as the first
%   realization, avoiding the need to simulate it again.
%
% additionalSeeds:
%   Seeds for the additional realizations.
%
% The resulting probabilities aggregate occupied-time counts across
% every realization, rather than averaging individual maxima.

    %% 1. Validate inputs

    validateattributes(numPucks, {'numeric'}, ...
        {'real','finite','scalar','integer','>=',1});

    validateattributes(simulationEndTime, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(timeStep, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    mode = lower(string(initializationMode));

    if ~isscalar(mode) || ...
            ~any(mode == ["uniform","clustered"])

        error('initializationMode must be "uniform" or "clustered".');

    end

    if mode == "clustered"

        validateattributes(clusterRadius, {'numeric'}, ...
            {'real','finite','scalar','positive'});

    end

    if isempty(additionalSeeds)
        additionalSeeds = zeros(1,0);
    else
        validateattributes(additionalSeeds, {'numeric'}, ...
            {'real','finite','vector','integer','nonnegative'});

        additionalSeeds = additionalSeeds(:).';

        if numel(unique(additionalSeeds)) ~= numel(additionalSeeds)
            error('Additional realization seeds must be unique.');
        end
    end

    if ~isempty(baseHistory)

        if mode ~= "uniform"
            error(['The supplied baseHistory is used only for the ' ...
                'uniform baseline experiment.']);
        end

        if isempty(baseSeed) || ~isscalar(baseSeed)
            error('A valid baseSeed must accompany baseHistory.');
        end

    end

    if isempty(puckObstacles)
        puckObstacles = zeros(0,4);
    elseif size(puckObstacles,2) ~= 4
        error('puckObstacles must have four columns.');
    end

    %% 2. Initialize ensemble accumulators

    template = [];

    occupancyCounts = [];
    sampleCountByBin = [];

    seedsUsed = zeros(0,1);

    pairCollisionCounts = zeros(0,1);
    obstacleCollisionCounts = zeros(0,1);
    wallCollisionCounts = zeros(0,1);
    projectionCorrectionCounts = zeros(0,1);

    numRealizations = 0;

    % Time-resolved puck positions from every realization.
    % Dimensions: time x puck x coordinate x realization.
    %
    % Coordinate 1 = local podium u
    % Coordinate 2 = local podium v

    sampledPuckPositions = [];
    stateSampleTimes = [];

    %% 3. Include an existing simulation, if provided

    if ~isempty(baseHistory)

        fprintf('\nUsing existing baseline realization (seed %d).\n', ...
            baseSeed);

        current = estimatePuckOccupancy( ...
            baseHistory, ...
            cfg.arena_rad, ...
            cfg.puck_rad, ...
            projectileRadius, ...
            arrivalTimeRange, ...
            timeSampleStep, ...
            gridStep, ...
            timeBinWidth);

        % Preserve native simulation positions at the integration timestep.
        [sampledPuckPositions,stateSampleTimes] = ...
            appendPuckStateSamples( ...
            sampledPuckPositions, ...
            stateSampleTimes, ...
            baseHistory, ...
            arrivalTimeRange);

        template = current;

        occupancyCounts = double(current.occupancyCounts);

        sampleCountByBin = ...
            double(current.sampleCountByTimeBin(:));

        numRealizations = numRealizations+1;

        seedsUsed(end+1,1) = baseSeed;

        pairCollisionCounts(end+1,1) = ...
            readDiagnostic(baseDiagnostics, ...
            'pairCollisionImpulseCount');

        obstacleCollisionCounts(end+1,1) = ...
            readDiagnostic(baseDiagnostics, ...
            'obstacleCollisionCount');

        wallCollisionCounts(end+1,1) = ...
            readDiagnostic(baseDiagnostics, ...
            'wallCollisionCount');

        projectionCorrectionCounts(end+1,1) = ...
            readDiagnostic(baseDiagnostics, ...
            'obstacleProjectionCorrections');

    end

    %% 4. Generate additional independent realizations

    for k = 1:numel(additionalSeeds)

        seed = additionalSeeds(k);

        fprintf('\nRealization %d of %d (%s), seed %d\n', ...
            k,numel(additionalSeeds),mode,seed);

        %% 4A. Generate initial positions and velocities

        [initialPositions,initialVelocities] = ...
            generateInitialConditions( ...
                cfg, ...
                numPucks, ...
                seed, ...
                mode, ...
                clusterRadius, ...
                puckObstacles);

        %% 4B. Simulate interacting pucks

        [Srun,runDiagnostics] = simulateMultiplePucks( ...
            cfg.arena_rad, ...
            cfg.puck_rad, ...
            initialPositions, ...
            initialVelocities, ...
            simulationEndTime, ...
            timeStep, ...
            puckObstacles);

        %% 4C. Estimate occupancy for this realization

        current = estimatePuckOccupancy( ...
            Srun, ...
            cfg.arena_rad, ...
            cfg.puck_rad, ...
            projectileRadius, ...
            arrivalTimeRange, ...
            timeSampleStep, ...
            gridStep, ...
            timeBinWidth);

            % Preserve this realization's native puck trajectories.
        [sampledPuckPositions,stateSampleTimes] = ...
            appendPuckStateSamples( ...
                sampledPuckPositions, ...
                stateSampleTimes, ...
                Srun, ...
                arrivalTimeRange);

        %% 4D. Initialize or accumulate counts

        if isempty(template)

            template = current;

            occupancyCounts = double(current.occupancyCounts);

            sampleCountByBin = ...
                double(current.sampleCountByTimeBin(:));

        else

            assertCompatibleOccupancy(template,current);

            occupancyCounts = occupancyCounts + ...
                double(current.occupancyCounts);

            sampleCountByBin = sampleCountByBin + ...
                double(current.sampleCountByTimeBin(:));

        end

        numRealizations = numRealizations+1;

        seedsUsed(end+1,1) = seed;

        pairCollisionCounts(end+1,1) = ...
            readDiagnostic(runDiagnostics, ...
            'pairCollisionImpulseCount');

        obstacleCollisionCounts(end+1,1) = ...
            readDiagnostic(runDiagnostics, ...
            'obstacleCollisionCount');

        wallCollisionCounts(end+1,1) = ...
            readDiagnostic(runDiagnostics, ...
            'wallCollisionCount');

        projectionCorrectionCounts(end+1,1) = ...
            readDiagnostic(runDiagnostics, ...
            'obstacleProjectionCorrections');

        fprintf('Pair collision impulses: %d\n', ...
            runDiagnostics.pairCollisionImpulseCount);

        clear Srun current;

    end

    %% 5. Verify that at least one realization was processed

    if numRealizations == 0

        error('No simulation realizations were provided.');

    end

    %% 6. Aggregate occupancy probabilities

    ensemble = template;

    ensemble.samplesPerRealizationByTimeBin = ...
        template.sampleCountByTimeBin;

    ensemble.occupancyCounts = occupancyCounts;

    ensemble.sampleCountByTimeBin = sampleCountByBin;

    ensemble.numRealizations = numRealizations;

    ensemble.realizationSeeds = seedsUsed;

    ensemble.numTimeSamplesPerRealization = ...
        numel(template.sampleTimes);

    ensemble.numTimeSamples = ...
        numRealizations*numel(template.sampleTimes);

    ensemble.totalSampleCount = sum(sampleCountByBin);

    %% Preserve time-resolved ensemble positions

    ensemble.sampledPuckPositions = sampledPuckPositions;

    ensemble.stateSampleTimes = stateSampleTimes;

    ensemble.positionCoordinateSystem = ...
        'podium-local [u,v]';

    ensemble.positionSampleStep = median(diff(stateSampleTimes));

    ensemble.numPucks = size(sampledPuckPositions,2);

    ensemble.numPositionSamples = numel(stateSampleTimes);

    ensemble.initializationMode = char(mode);

    if mode == "clustered"
        ensemble.clusterRadius = clusterRadius;
    else
        ensemble.clusterRadius = NaN;
    end

    %% 6A. Calculate probability in each temporal bin

    nBins = numel(template.timeBinEdges)-1;

    probabilityByTimeBin = ...
        NaN(size(occupancyCounts));

    for b = 1:nBins

        if sampleCountByBin(b) == 0
            continue;
        end

        currentProbability = ...
            occupancyCounts(:,:,b)/sampleCountByBin(b);

        currentProbability(~template.insideArena) = NaN;

        probabilityByTimeBin(:,:,b) = currentProbability;

    end

    ensemble.probabilityByTimeBin = probabilityByTimeBin;

    %% 6B. Calculate overall time-and-configuration probability

    totalSampleCount = sum(sampleCountByBin);

    overallCounts = sum(occupancyCounts,3);

    overallProbability = overallCounts/totalSampleCount;

    overallProbability(~template.insideArena) = NaN;

    ensemble.overallProbability = overallProbability;

    %% 7. Find maximum occupancy locations

    validRows = find(template.insideArena);

    maxProbabilityByTimeBin = NaN(nBins,1);

    bestLocationByTimeBin = NaN(nBins,2);

    for b = 1:nBins

        currentProbability = probabilityByTimeBin(:,:,b);

        values = currentProbability(validRows);

        if isempty(values) || all(~isfinite(values))
            continue;
        end

        [maximum,index] = max(values);

        linearIndex = validRows(index);

        [row,col] = ind2sub( ...
            size(template.insideArena),linearIndex);

        maxProbabilityByTimeBin(b) = maximum;

        bestLocationByTimeBin(b,:) = ...
            [template.uGrid(col),template.vGrid(row)];

    end

    ensemble.maxProbabilityByTimeBin = ...
        maxProbabilityByTimeBin;

    ensemble.bestLocationByTimeBin = ...
        bestLocationByTimeBin;

    %% 7A. Overall maximum

    overallForSearch = overallProbability;

    overallForSearch(~isfinite(overallForSearch)) = -Inf;

    [maxOverall,linearIndex] = max(overallForSearch(:));

    [bestRow,bestCol] = ind2sub( ...
        size(overallProbability),linearIndex);

    ensemble.maxOverallProbability = maxOverall;

    ensemble.bestOverallLocation = [ ...
        template.uGrid(bestCol), ...
        template.vGrid(bestRow)];

    %% 8. Package simulation diagnostics

    diagnostics = table( ...
        (1:numRealizations).', ...
        seedsUsed, ...
        pairCollisionCounts, ...
        obstacleCollisionCounts, ...
        wallCollisionCounts, ...
        projectionCorrectionCounts, ...
        'VariableNames',{ ...
            'Realization', ...
            'Seed', ...
            'PairCollisionImpulses', ...
            'ObstacleCollisionEvents', ...
            'WallCollisionCorrections', ...
            'ObstacleProjectionCorrections'});

    %% 9. Report summary

    [bestWindowProbability,bestBin] = ...
        max(maxProbabilityByTimeBin);

    fprintf('\nOccupancy ensemble completed.\n');
    fprintf('Mode: %s\n',mode);
    fprintf('Realizations: %d\n',numRealizations);
    fprintf('Maximum overall occupancy: %.4f\n',maxOverall);
    fprintf('Best temporal-window occupancy: %.4f\n', ...
        bestWindowProbability);

    fprintf('Best overall location: [%.2f, %.2f] m\n', ...
        ensemble.bestOverallLocation);

    fprintf('Best temporal window: %.2f to %.2f s\n', ...
        template.timeBinEdges(bestBin), ...
        template.timeBinEdges(bestBin+1));

end


%% ========================================================================
% Local helper: Generate initial positions and velocities
% ========================================================================

function [positions,velocities] = generateInitialConditions( ...
    cfg,numPucks,seed,mode,clusterRadius,obstacles)

    oldRngState = rng;

    rngRestore = onCleanup(@()rng(oldRngState)); %#ok<NASGU>

    rng(seed,'twister');

    effectiveRadius = cfg.arena_rad-cfg.puck_rad;

    minimumSeparation = 2.5*cfg.puck_rad;

    obstacleMargin = 0.02;

    p0 = cfg.puck_initial_pos(:).';

    v0 = cfg.puck_v0*[ ...
        cosd(cfg.puck_deg0), ...
        sind(cfg.puck_deg0)];

    if norm(p0) > effectiveRadius
        error('Puck 1 initial position is outside the usable arena.');
    end

    % Verify puck 1 is clear of fixed obstacles.

    if ~isempty(obstacles)

        obstacleDistances = vecnorm( ...
            obstacles(:,1:2)-p0,2,2);

        requiredDistances = ...
            obstacles(:,3)+cfg.puck_rad+obstacleMargin;

        if any(obstacleDistances < requiredDistances)
            error('Puck 1 initial position overlaps an obstacle margin.');
        end

    end

    positions = zeros(numPucks,2);
    velocities = zeros(numPucks,2);

    positions(1,:) = p0;
    velocities(1,:) = v0;

    %% Place remaining pucks

    for i = 2:numPucks

        accepted = false;

        for attempt = 1:10000

            angle = 2*pi*rand;

            switch mode

                case "uniform"

                    radius = effectiveRadius*sqrt(rand);

                    candidate = radius*[ ...
                        cos(angle),sin(angle)];

                case "clustered"

                    radius = clusterRadius*sqrt(rand);

                    candidate = p0+radius*[ ...
                        cos(angle),sin(angle)];

            end

            % All puck centers must remain inside the arena.

            if norm(candidate) > effectiveRadius
                continue;
            end

            % Avoid overlaps with previously placed pucks.

            distances = vecnorm( ...
                positions(1:i-1,:)-candidate,2,2);

            separatedFromPucks = ...
                all(distances >= minimumSeparation);

            % Avoid fixed obstacles.

            if isempty(obstacles)

                separatedFromObstacles = true;

            else

                obstacleDistances = vecnorm( ...
                    obstacles(:,1:2)-candidate,2,2);

                requiredDistances = ...
                    obstacles(:,3)+cfg.puck_rad+obstacleMargin;

                separatedFromObstacles = ...
                    all(obstacleDistances >= requiredDistances);

            end

            if separatedFromPucks && separatedFromObstacles

                positions(i,:) = candidate;

                accepted = true;

                break;

            end

        end

        if ~accepted

            error(['Could not place puck %d for mode "%s". ' ...
                'Try increasing clusterRadius or reducing ' ...
                'the requested number of pucks.'],i,mode);

        end

        % Preserve the common initial speed while randomizing direction.

        direction = 2*pi*rand;

        velocities(i,:) = cfg.puck_v0*[ ...
            cos(direction),sin(direction)];

    end

end


%% ========================================================================
% Local helper: Ensure occupancy grids are compatible
% ========================================================================

function assertCompatibleOccupancy(reference,current)

    if ~isequal(reference.uGrid,current.uGrid) || ...
            ~isequal(reference.vGrid,current.vGrid)

        error('Occupancy grids differ between realizations.');

    end

    if numel(reference.timeBinEdges) ~= ...
            numel(current.timeBinEdges) || ...
            any(abs(reference.timeBinEdges-current.timeBinEdges)>1e-10)

        error('Temporal bins differ between realizations.');

    end

    if ~isequal(size(reference.occupancyCounts), ...
            size(current.occupancyCounts))

        error('Occupancy array dimensions differ between realizations.');

    end

end


%% ========================================================================
% Local helper: Safely read a simulation diagnostic
% ========================================================================

function value = readDiagnostic(S,fieldName)

    value = NaN;

    if isstruct(S) && isfield(S,fieldName)

        candidate = S.(fieldName);

        if isnumeric(candidate) && isscalar(candidate)
            value = double(candidate);
        end

    end

end


%% ========================================================================
% Local helper: Preserve native puck position samples
% ========================================================================

function [positions,sampleTimes] = appendPuckStateSamples( ...
    positions,sampleTimes,S,arrivalTimeRange)
%APPENDPUCKSTATESAMPLES Append one realization to the position ensemble.
%
% Stores native simulation positions in podium-local coordinates.
%
% Array dimensions:
%   time x puck x coordinate x realization
%
% Coordinate index:
%   1 = u
%   2 = v

    %% Validate simulation history

    requiredFields = {'t','X','Y'};

    for k = 1:numel(requiredFields)

        if ~isfield(S,requiredFields{k})
            error('Missing simulation field S.%s.', ...
                requiredFields{k});
        end

    end

    t = S.t(:);

    if size(S.X,1) ~= numel(t) || ...
            size(S.Y,1) ~= numel(t)

        error('Puck position histories must match the time vector.');

    end

    if size(S.X,2) ~= size(S.Y,2)

        error('S.X and S.Y must contain the same number of pucks.');

    end

    %% Locate samples bracketing the requested time interval

    if arrivalTimeRange(1) < t(1) || ...
            arrivalTimeRange(2) > t(end)

        error('Simulation does not cover the requested arrival interval.');

    end

    firstIndex = find(t <= arrivalTimeRange(1),1,'last');

    lastIndex = find(t >= arrivalTimeRange(2),1,'first');

    indices = firstIndex:lastIndex;

    currentTimes = t(indices);

    currentX = S.X(indices,:);
    currentY = S.Y(indices,:);

    %% Initialize or validate ensemble storage

    nTimes = numel(currentTimes);
    nPucks = size(currentX,2);

    if isempty(positions)

        sampleTimes = currentTimes;

        positions = zeros( ...
            nTimes,nPucks,2,0,'single');

    else

        if numel(sampleTimes) ~= nTimes || ...
                any(abs(sampleTimes-currentTimes)>1e-10)

            error('Simulation time grids differ between realizations.');

        end

        if size(positions,2) ~= nPucks

            error('Number of pucks differs between realizations.');

        end

    end

    %% Append this realization

    realizationIndex = size(positions,4)+1;

    positions(:,:,1,realizationIndex) = single(currentX);

    positions(:,:,2,realizationIndex) = single(currentY);

end