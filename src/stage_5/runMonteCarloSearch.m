
function results = runMonteCarloSearch( ...
    cfg, processed_wind_data, wind_time_origin, ...
    projectile_tspan, launcher_position, ...
    surface_point, surface_normal, projectile_radius, ...
    puck_state_fcn, podium_basis)
%RUNMONTECARLOSEARCH Search launch configurations for valid trajectories.
%
% A valid trajectory must:
%   1. Reach the podium surface.
%   2. Avoid being blocked by an obstacle before reaching the surface.
%   3. Land entirely inside the arena.
%
% The search continues until the requested number of valid trajectories
% has been collected, or the maximum number of attempts is reached.
%
% Candidate launch configurations are tested in round-robin order.
% Each configuration receives the same firing-time sample in each round.
%
% Required configuration fields:
%   monteCarlo_theta_values
%   monteCarlo_azimuth_values
%   monteCarlo_num_valid_trajectories
%   monteCarlo_seed
%   monteCarlo_fire_time_range
%   puck_rad
%   arena_rad
%
% Optional configuration fields:
%   monteCarlo_max_attempts
%   monteCarlo_checkpoint_interval
%   obst
%
% OUTPUT:
%   results
%
%   theta_values
%   azimuth_values
%   fire_times
%
%   hit_probability
%   hit_count
%   trial_count
%   standard_error
%
%   attempt_count
%   valid_trajectory_count
%   outside_arena_count
%   reached_podium_count
%
%   obstacle_collision_count
%   obstacle_contact_count
%   no_impact_count
%   evaluated_count
%
%   shot_results
%   impact_positions
%   all_impact_positions
%
%   convergence
%   best
%   configuration
%
% IMPORTANT:
%   trial_count is the number of VALID trajectories for each
%   configuration, not the number of attempted shots.
%
%   hit_probability is therefore the estimated probability of hitting
%   a puck, conditional on the projectile landing inside the arena.
%
%   podium_basis is required even when there are no obstacles because
%   it is used to calculate podium-local impact coordinates.
%
%   The podium basis may be left-handed. Only orthonormality and
%   agreement with surface_normal are checked.


    %% Validate configuration

    requiredFields = { ...
        'monteCarlo_theta_values', ...
        'monteCarlo_azimuth_values', ...
        'monteCarlo_num_valid_trajectories', ...
        'monteCarlo_seed', ...
        'monteCarlo_fire_time_range', ...
        'puck_rad', ...
        'arena_rad'};

    for k = 1:numel(requiredFields)

        if ~isfield(cfg, requiredFields{k})

            error('Missing configuration field: cfg.%s', ...
                requiredFields{k});

        end

    end


    %% Resolve candidate launch-angle grid

    thetaValues = cfg.monteCarlo_theta_values(:).';
    azimuthValues = cfg.monteCarlo_azimuth_values(:).';

    validateattributes(thetaValues, {'numeric'}, ...
        {'real', 'finite', 'vector', 'nonempty'});

    validateattributes(azimuthValues, {'numeric'}, ...
        {'real', 'finite', 'vector', 'nonempty'});

    if any(thetaValues < -90 | thetaValues > 90)

        error('Elevation angles must lie between -90 and 90 degrees.');

    end

    if any(azimuthValues < 0 | azimuthValues > 360)

        error('Azimuth angles must lie between 0 and 360 degrees.');

    end

    % Remove duplicate angles while preserving the supplied order.
    thetaValues = unique(thetaValues, 'stable');

    % 0 and 360 degrees represent the same azimuth.
    azimuthValues = mod(azimuthValues, 360);
    azimuthValues = unique(azimuthValues, 'stable');

    nTheta = numel(thetaValues);
    nAzimuth = numel(azimuthValues);

    nConfigurations = nTheta * nAzimuth;


    %% Validate Monte Carlo parameters

    validateattributes(cfg.monteCarlo_num_valid_trajectories, ...
        {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive', 'integer'});

    validateattributes(cfg.monteCarlo_seed, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative', 'integer'});

    validateattributes(cfg.puck_rad, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(cfg.arena_rad, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if cfg.monteCarlo_seed > 2^32 - 1

        error('Random seed exceeds the supported range.');

    end

    targetValidTrajectories = ...
        cfg.monteCarlo_num_valid_trajectories;

    puckRadius = cfg.puck_rad;
    arenaRadius = cfg.arena_rad;


    %% Resolve maximum number of attempts

    if isfield(cfg, 'monteCarlo_max_attempts') && ...
            ~isempty(cfg.monteCarlo_max_attempts)

        maxAttempts = cfg.monteCarlo_max_attempts;

    else

        % Default: 50 attempts per requested valid trajectory.
        maxAttempts = max(500, 50 * targetValidTrajectories);

    end

    validateattributes(maxAttempts, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive', 'integer'});

    if maxAttempts < targetValidTrajectories

        error(['monteCarlo_max_attempts cannot be smaller than ' ...
            'monteCarlo_num_valid_trajectories.']);

    end


    %% Define arena acceptance radius

    % The projectile centre must remain sufficiently far inside the
    % arena boundary that the entire projectile fits on the arena.

    maximumImpactRadius = arenaRadius - projectile_radius;

    if maximumImpactRadius <= 0

        error(['Projectile radius must be smaller than ' ...
            'arena radius.']);

    end


    %% Validate firing-time interval

    fireTimeRange = cfg.monteCarlo_fire_time_range(:).';

    validateattributes(fireTimeRange, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    if fireTimeRange(1) < 0 || ...
        fireTimeRange(2) < fireTimeRange(1)

    error(['Invalid Monte Carlo firing-time interval. ' ...
        'The interval must be nonnegative and its upper ' ...
        'endpoint must be greater than or equal to its lower endpoint.']);

    end

    %% Configure optional convergence analysis

    if isfield(cfg, 'monteCarlo_checkpoint_interval') && ...
            ~isempty(cfg.monteCarlo_checkpoint_interval)

        checkpointInterval = cfg.monteCarlo_checkpoint_interval;

        validateattributes(checkpointInterval, {'numeric'}, ...
            {'real', 'finite', 'scalar', 'positive'});

    else

        checkpointInterval = [];

    end


    %% Validate projectile inputs

    if ~isdatetime(wind_time_origin) || ...
            ~isscalar(wind_time_origin) || isnat(wind_time_origin)

        error('wind_time_origin must be a valid datetime.');

    end

    validateattributes(projectile_tspan, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    projectile_tspan = projectile_tspan(:).';

    if any(diff(projectile_tspan) <= 0) || ...
            abs(projectile_tspan(1)) > 1e-12

        error(['projectile_tspan must be increasing and ' ...
            'begin at zero.']);

    end

    validateattributes(launcher_position, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_point, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_normal, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(projectile_radius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if norm(surface_normal) == 0

        error('surface_normal must be nonzero.');

    end

    if ~isa(puck_state_fcn, 'function_handle')

        error('puck_state_fcn must be a function handle.');

    end

    launcher_position = launcher_position(:);
    surface_point = surface_point(:);
    surface_normal = surface_normal(:);


    %% Validate podium basis

    % A basis is now required even when obstacles are absent.
    % It is used to calculate local impact coordinates.

    if nargin < 10 || isempty(podium_basis)

        error('A podium_basis is required for arena validation.');

    end

    validateattributes(podium_basis, {'numeric'}, ...
        {'real', 'finite', 'size', [3, 3]});

    normalizedNormal = surface_normal / norm(surface_normal);

    orthogonalityError = norm( ...
        podium_basis.' * podium_basis - eye(3), 'fro');

    if orthogonalityError > 1e-8

        error('podium_basis must be orthonormal.');

    end

    if norm(podium_basis(:, 3) - normalizedNormal) > 1e-8

        error(['podium_basis(:,3) must agree with ' ...
            'surface_normal.']);

    end

    % Do not enforce a positive determinant. The project's podium
    % coordinate basis may be left-handed.


    %% Resolve obstacle configuration

    if isfield(cfg, 'obst') && ~isempty(cfg.obst)

        obst = cfg.obst;

        validateattributes(obst, {'numeric'}, ...
            {'real', 'finite', '2d', 'ncols', 4});

        if any(obst(:, 3) <= 0) || any(obst(:, 4) <= 0)

            error('Obstacle radii and heights must be positive.');

        end

    else

        obst = zeros(0, 4);

    end


    %% Generate reproducible firing-time samples

    % Preserve the caller's random-number generator state.

    previousRng = rng;

    rngCleanup = onCleanup(@() rng(previousRng)); %#ok<NASGU>

    rng(cfg.monteCarlo_seed, 'twister');

    % Each complete round evaluates every candidate configuration once.
    nRounds = ceil(maxAttempts / nConfigurations);

    % Every configuration uses the same firing time during a given
    % round. This preserves common random numbers.

    fireTimePool = fireTimeRange(1) + ...
        diff(fireTimeRange) * rand(nRounds, 1);

    fireTimePool = sort(fireTimePool);


    %% Configure temporal checkpoints

    if isempty(checkpointInterval)

        checkpointTimes = [];

    else

        checkpointTimes = ...
            fireTimeRange(1) + checkpointInterval : ...
            checkpointInterval : fireTimeRange(2);

        if isempty(checkpointTimes) || ...
                checkpointTimes(end) < fireTimeRange(2)

            checkpointTimes(end + 1) = fireTimeRange(2);

        end

    end

    nCheckpoints = numel(checkpointTimes);


    %% Preallocate configuration-level counters

    attemptCount = zeros(nTheta, nAzimuth);

    reachedPodiumCount = zeros(nTheta, nAzimuth);

    validTrajectoryCount = zeros(nTheta, nAzimuth);

    outsideArenaCount = zeros(nTheta, nAzimuth);

    hitCount = zeros(nTheta, nAzimuth);

    obstacleBlockedCount = zeros(nTheta, nAzimuth);

    obstacleContactCount = zeros(nTheta, nAzimuth);

    noImpactCount = zeros(nTheta, nAzimuth);

    evaluatedCount = zeros(nTheta, nAzimuth);


    %% Preallocate per-attempt result records

    trialNumber = zeros(maxAttempts, 1);

    thetaIndexResult = zeros(maxAttempts, 1);

    azimuthIndexResult = zeros(maxAttempts, 1);

    elevationResult = zeros(maxAttempts, 1);

    azimuthResult = zeros(maxAttempts, 1);

    fireTimeResult = zeros(maxAttempts, 1);

    statusResult = cell(maxAttempts, 1);

    hitResult = false(maxAttempts, 1);

    impactFoundResult = false(maxAttempts, 1);

    reachedPodiumResult = false(maxAttempts, 1);

    insideArenaResult = false(maxAttempts, 1);

    validTrajectoryResult = false(maxAttempts, 1);

    validTrajectoryNumberResult = NaN(maxAttempts, 1);

    impactTimeResult = NaN(maxAttempts, 1);

    impactPositionResult = NaN(maxAttempts, 3);

    impactRadiusResult = NaN(maxAttempts, 1);

    puckQueryTimeResult = NaN(maxAttempts, 1);

    nearestDistanceResult = NaN(maxAttempts, 1);

    nearestClearanceResult = NaN(maxAttempts, 1);

    obstacleBlockedResult = false(maxAttempts, 1);

    obstacleContactResult = false(maxAttempts, 1);

    obstacleTimeResult = NaN(maxAttempts, 1);

    obstacleIndexResult = NaN(maxAttempts, 1);


    %% Display experiment configuration

    fprintf('\nStage 5 Monte Carlo search\n');
    fprintf('--------------------------\n');

    fprintf('Elevation configurations: %d\n', nTheta);

    fprintf('Azimuth configurations:   %d\n', nAzimuth);

    fprintf('Total angle configurations: %d\n', nConfigurations);

    fprintf('Target valid trajectories: %d\n', ...
        targetValidTrajectories);

    fprintf('Maximum attempts:          %d\n', maxAttempts);

    fprintf('Firing-time range:         %.3f to %.3f s\n', ...
        fireTimeRange(1), fireTimeRange(2));

    fprintf('Random seed:               %d\n', cfg.monteCarlo_seed);

    fprintf('Arena radius:              %.3f m\n', arenaRadius);

    fprintf('Maximum impact radius:     %.3f m\n', ...
        maximumImpactRadius);

    fprintf('Projectile radius:         %.4f m\n', projectile_radius);

    fprintf('Obstacles:                 %d\n\n', size(obst, 1));


    %% Explore launch configurations

    attemptNumber = 0;

    validTotal = 0;

    while attemptNumber < maxAttempts && ...
            validTotal < targetValidTrajectories

        attemptNumber = attemptNumber + 1;

        %% Select configuration in round-robin order

        configurationIndex = ...
            mod(attemptNumber - 1, nConfigurations) + 1;

        [iTheta, iAzimuth] = ind2sub( ...
            [nTheta, nAzimuth], configurationIndex);

        thetaDeg = thetaValues(iTheta);

        azimuthDeg = azimuthValues(iAzimuth);

        %% Select common firing time for this round

        roundIndex = floor( ...
            (attemptNumber - 1) / nConfigurations) + 1;

        fireTime = fireTimePool(roundIndex);

        %% Synchronize projectile launch with wind time

        shotLaunchTime = ...
            wind_time_origin + seconds(fireTime);


        %% Evaluate one shot

    % Always pass podium_basis.
    % simulateAndEvaluateShot requires it even when there are no obstacles.

    shot = simulateAndEvaluateShot( ...
        thetaDeg, azimuthDeg, cfg, ...
        processed_wind_data, shotLaunchTime, ...
        projectile_tspan, launcher_position, ...
        surface_point, surface_normal, ...
        projectile_radius, puckRadius, ...
        fireTime, puck_state_fcn, podium_basis);


        %% Record basic attempt information

        trialNumber(attemptNumber) = attemptNumber;

        thetaIndexResult(attemptNumber) = iTheta;

        azimuthIndexResult(attemptNumber) = iAzimuth;

        elevationResult(attemptNumber) = thetaDeg;

        azimuthResult(attemptNumber) = azimuthDeg;

        fireTimeResult(attemptNumber) = fireTime;


        %% Determine whether a surface impact occurred

        hasImpact = ~isempty(shot.impact) && ...
            isfield(shot.impact, 'found') && ...
            shot.impact.found;

        impactFoundResult(attemptNumber) = hasImpact;


        %% Record obstacle information

        obstacleBlocked = shot.obstacleBlockedShot;

        obstacleBlockedResult(attemptNumber) = obstacleBlocked;

        obstacleFound = false;

        if ~isempty(shot.obstacleCollision) && ...
                isfield(shot.obstacleCollision, 'found') && ...
                shot.obstacleCollision.found

            obstacleFound = true;

            obstacleContactResult(attemptNumber) = true;

            obstacleTimeResult(attemptNumber) = ...
                shot.obstacleCollision.time;

            obstacleIndexResult(attemptNumber) = ...
                shot.obstacleCollision.obstacleIndex;

        end


        %% Check podium impact and arena containment

        impactRadius = NaN;

        insideArena = false;

        unobstructedImpact = hasImpact && ~obstacleBlocked;

        if hasImpact

            impactPosition = shot.impact.position(:);

            impactTimeResult(attemptNumber) = shot.impact.time;

            impactPositionResult(attemptNumber, :) = ...
                impactPosition.';

            % Convert the impact position into podium-local coordinates.

            displacement = impactPosition - surface_point;

            u = dot(displacement, podium_basis(:, 1));

            v = dot(displacement, podium_basis(:, 2));

            impactRadius = hypot(u, v);

            impactRadiusResult(attemptNumber) = impactRadius;

            insideArena = ...
                impactRadius <= maximumImpactRadius;

        end

        reachedPodiumResult(attemptNumber) = unobstructedImpact;

        insideArenaResult(attemptNumber) = ...
            unobstructedImpact && insideArena;


        %% Classify trajectory validity

        validTrajectory = unobstructedImpact && insideArena;

        validTrajectoryResult(attemptNumber) = validTrajectory;

        if unobstructedImpact && ~insideArena

            % The projectile intersected the podium plane, but its
            % impact point was outside the usable arena.

            shot.status = 'outside_arena';

            shot.hit = false;

            outsideArenaCount(iTheta, iAzimuth) = ...
                outsideArenaCount(iTheta, iAzimuth) + 1;

        end


        %% Record the final status

        statusResult{attemptNumber} = char(shot.status);


        %% Record puck-query information

        if isfield(shot, 'puckQueryTime') && ...
                ~isempty(shot.puckQueryTime) && ...
                isfinite(shot.puckQueryTime)

            puckQueryTimeResult(attemptNumber) = ...
                shot.puckQueryTime;

        end

        if isfield(shot, 'collision') && ...
                ~isempty(shot.collision)

            if isfield(shot.collision, 'nearestDistance')

                nearestDistanceResult(attemptNumber) = ...
                    shot.collision.nearestDistance;

            end

            if isfield(shot.collision, 'nearestClearance')

                nearestClearanceResult(attemptNumber) = ...
                    shot.collision.nearestClearance;

            end

        end


        %% Record hit outcome

        % Only valid trajectories contribute to hit statistics.

        shotHit = validTrajectory && ...
            isfield(shot, 'hit') && logical(shot.hit);

        hitResult(attemptNumber) = shotHit;


        %% Update configuration-level counters

        attemptCount(iTheta, iAzimuth) = ...
            attemptCount(iTheta, iAzimuth) + 1;

        if unobstructedImpact

            reachedPodiumCount(iTheta, iAzimuth) = ...
                reachedPodiumCount(iTheta, iAzimuth) + 1;

        end

        if validTrajectory

            validTotal = validTotal + 1;

            validTrajectoryCount(iTheta, iAzimuth) = ...
                validTrajectoryCount(iTheta, iAzimuth) + 1;

            evaluatedCount(iTheta, iAzimuth) = ...
                evaluatedCount(iTheta, iAzimuth) + 1;

            validTrajectoryNumberResult(attemptNumber) = validTotal;

        end

        if shotHit

            hitCount(iTheta, iAzimuth) = ...
                hitCount(iTheta, iAzimuth) + 1;

        end

        if obstacleBlocked

            obstacleBlockedCount(iTheta, iAzimuth) = ...
                obstacleBlockedCount(iTheta, iAzimuth) + 1;

        end

        if obstacleFound

            obstacleContactCount(iTheta, iAzimuth) = ...
                obstacleContactCount(iTheta, iAzimuth) + 1;

        end

        if strcmp(shot.status, 'no_surface_impact')

            noImpactCount(iTheta, iAzimuth) = ...
                noImpactCount(iTheta, iAzimuth) + 1;

        end


        %% Report progress

        completedRound = mod(attemptNumber, nConfigurations) == 0;

        targetReached = validTotal >= targetValidTrajectories;

        finalAttempt = attemptNumber >= maxAttempts;

        if completedRound || targetReached || finalAttempt

            fprintf(['Attempt %d/%d | Valid trajectories: %d/%d | ' ...
                'Outside arena: %d | Obstacle blocked: %d\n'], ...
                attemptNumber, maxAttempts, ...
                validTotal, targetValidTrajectories, ...
                sum(outsideArenaCount(:)), ...
                sum(obstacleBlockedCount(:)));

        end

    end


    %% Trim per-attempt arrays to actual number of attempts

    nAttempts = attemptNumber;

    trialNumber = trialNumber(1:nAttempts);

    thetaIndexResult = thetaIndexResult(1:nAttempts);

    azimuthIndexResult = azimuthIndexResult(1:nAttempts);

    elevationResult = elevationResult(1:nAttempts);

    azimuthResult = azimuthResult(1:nAttempts);

    fireTimeResult = fireTimeResult(1:nAttempts);

    statusResult = statusResult(1:nAttempts);

    hitResult = hitResult(1:nAttempts);

    impactFoundResult = impactFoundResult(1:nAttempts);

    reachedPodiumResult = reachedPodiumResult(1:nAttempts);

    insideArenaResult = insideArenaResult(1:nAttempts);

    validTrajectoryResult = validTrajectoryResult(1:nAttempts);

    validTrajectoryNumberResult = ...
        validTrajectoryNumberResult(1:nAttempts);

    impactTimeResult = impactTimeResult(1:nAttempts);

    impactPositionResult = impactPositionResult(1:nAttempts, :);

    impactRadiusResult = impactRadiusResult(1:nAttempts);

    puckQueryTimeResult = puckQueryTimeResult(1:nAttempts);

    nearestDistanceResult = nearestDistanceResult(1:nAttempts);

    nearestClearanceResult = nearestClearanceResult(1:nAttempts);

    obstacleBlockedResult = obstacleBlockedResult(1:nAttempts);

    obstacleContactResult = obstacleContactResult(1:nAttempts);

    obstacleTimeResult = obstacleTimeResult(1:nAttempts);

    obstacleIndexResult = obstacleIndexResult(1:nAttempts);


    %% Calculate conditional hit probabilities

    % The denominator is the number of valid trajectories, not attempts.

    trialCount = validTrajectoryCount;

    hitProbability = NaN(nTheta, nAzimuth);

    standardError = NaN(nTheta, nAzimuth);

    hasValidSamples = trialCount > 0;

    hitProbability(hasValidSamples) = ...
        hitCount(hasValidSamples) ./ trialCount(hasValidSamples);

    standardError(hasValidSamples) = sqrt( ...
        hitProbability(hasValidSamples) .* ...
        (1 - hitProbability(hasValidSamples)) ./ ...
        trialCount(hasValidSamples));


    %% Construct per-attempt results table

    shotResults = table( ...
        trialNumber, ...
        elevationResult, ...
        azimuthResult, ...
        fireTimeResult, ...
        statusResult, ...
        hitResult, ...
        impactFoundResult, ...
        reachedPodiumResult, ...
        insideArenaResult, ...
        validTrajectoryResult, ...
        validTrajectoryNumberResult, ...
        impactTimeResult, ...
        impactPositionResult(:, 1), ...
        impactPositionResult(:, 2), ...
        impactPositionResult(:, 3), ...
        impactRadiusResult, ...
        puckQueryTimeResult, ...
        nearestDistanceResult, ...
        nearestClearanceResult, ...
        obstacleContactResult, ...
        obstacleBlockedResult, ...
        obstacleTimeResult, ...
        obstacleIndexResult, ...
        'VariableNames', { ...
            'Trial', ...
            'Elevation_deg', ...
            'Azimuth_deg', ...
            'FireTime_s', ...
            'Status', ...
            'Hit', ...
            'ImpactFound', ...
            'ReachedPodium', ...
            'InsideArena', ...
            'ValidTrajectory', ...
            'ValidTrajectoryNumber', ...
            'ImpactTime_s', ...
            'ImpactX_m', ...
            'ImpactY_m', ...
            'ImpactZ_m', ...
            'ImpactRadius_m', ...
            'PuckQueryTime_s', ...
            'NearestPuckDistance_m', ...
            'NearestClearance_m', ...
            'ObstacleContact', ...
            'ObstacleBlocked', ...
            'ObstacleTime_s', ...
            'ObstacleIndex'});


    %% Extract valid trajectory impact positions

    impactVariableNames = { ...
        'Elevation_deg', ...
        'Azimuth_deg', ...
        'FireTime_s', ...
        'ImpactTime_s', ...
        'ImpactX_m', ...
        'ImpactY_m', ...
        'ImpactZ_m', ...
        'ImpactRadius_m', ...
        'Hit', ...
        'Status', ...
        'ValidTrajectoryNumber'};

    % This is the main impact table used by the visualization.
    % Every row represents a valid trajectory inside the arena.

    impactPositions = shotResults( ...
        validTrajectoryResult, impactVariableNames);


    %% Also retain all unobstructed podium-plane impacts

    % This second table includes impacts outside the arena. It is useful
    % for diagnosing whether the angle grid is reaching the podium.

    allImpactPositions = shotResults( ...
        reachedPodiumResult, impactVariableNames);


    %% Optional cumulative convergence analysis

    convergence = struct();

    convergence.enabled = ~isempty(checkpointInterval);

    convergence.checkpoint_times = checkpointTimes;

    convergence.sample_count = zeros(1, nCheckpoints);

    convergence.valid_sample_count = zeros(1, nCheckpoints);

    convergence.attempt_count = zeros( ...
        nTheta, nAzimuth, nCheckpoints);

    convergence.valid_trajectory_count = zeros( ...
        nTheta, nAzimuth, nCheckpoints);

    convergence.hit_count = zeros( ...
        nTheta, nAzimuth, nCheckpoints);

    convergence.hit_probability = NaN( ...
        nTheta, nAzimuth, nCheckpoints);

    convergence.standard_error = NaN( ...
        nTheta, nAzimuth, nCheckpoints);

    for c = 1:nCheckpoints

        % Only include attempts whose firing time is at or before
        % the current checkpoint.

        timeMask = fireTimeResult <= checkpointTimes(c);

        convergence.sample_count(c) = sum(timeMask);

        if ~any(timeMask)
            continue;
        end

        convergence.attempt_count(:, :, c) = accumarray( ...
            [thetaIndexResult(timeMask), ...
             azimuthIndexResult(timeMask)], ...
            1, [nTheta, nAzimuth]);

        validMask = timeMask & validTrajectoryResult;

        if any(validMask)

            validLinearIndices = sub2ind( ...
                [nTheta, nAzimuth], ...
                thetaIndexResult(validMask), ...
                azimuthIndexResult(validMask));

            currentValidCounts = accumarray( ...
                validLinearIndices, 1, [nConfigurations, 1]);

            currentValidCounts = reshape( ...
                currentValidCounts, nTheta, nAzimuth);

            convergence.valid_trajectory_count(:, :, c) = ...
                currentValidCounts;

            convergence.valid_sample_count(c) = ...
                sum(currentValidCounts(:));

        end

        hitMask = timeMask & hitResult;

        if any(hitMask)

            hitLinearIndices = sub2ind( ...
                [nTheta, nAzimuth], ...
                thetaIndexResult(hitMask), ...
                azimuthIndexResult(hitMask));

            currentHitCounts = accumarray( ...
                hitLinearIndices, 1, [nConfigurations, 1]);

            currentHitCounts = reshape( ...
                currentHitCounts, nTheta, nAzimuth);

            convergence.hit_count(:, :, c) = currentHitCounts;

        end

        currentValidCounts = ...
            convergence.valid_trajectory_count(:, :, c);

        currentHitCounts = convergence.hit_count(:, :, c);

        currentHasSamples = currentValidCounts > 0;

        currentProbability = NaN(nTheta, nAzimuth);

        currentProbability(currentHasSamples) = ...
            currentHitCounts(currentHasSamples) ./ ...
            currentValidCounts(currentHasSamples);

        convergence.hit_probability(:, :, c) = currentProbability;

        currentSE = NaN(nTheta, nAzimuth);

        currentSE(currentHasSamples) = sqrt( ...
            currentProbability(currentHasSamples) .* ...
            (1 - currentProbability(currentHasSamples)) ./ ...
            currentValidCounts(currentHasSamples));

        convergence.standard_error(:, :, c) = currentSE;

    end


    %% Identify best sampled configuration

    best = struct();

    best.theta_deg = NaN;

    best.azimuth_deg = NaN;

    best.hit_probability = NaN;

    best.hit_count = 0;

    best.trial_count = 0;

    best.attempt_count = 0;

    best.standard_error = NaN;

    if any(hasValidSamples(:))

        % Configurations without valid trajectories are excluded.

        candidateProbabilities = hitProbability;

        candidateProbabilities(~hasValidSamples) = -Inf;

        [bestProbability, bestLinearIndex] = ...
            max(candidateProbabilities(:));

        [bestThetaIndex, bestAzimuthIndex] = ...
            ind2sub(size(hitProbability), bestLinearIndex);

        best.theta_deg = thetaValues(bestThetaIndex);

        best.azimuth_deg = azimuthValues(bestAzimuthIndex);

        best.hit_probability = bestProbability;

        best.hit_count = hitCount(bestThetaIndex, bestAzimuthIndex);

        best.trial_count = ...
            validTrajectoryCount(bestThetaIndex, bestAzimuthIndex);

        best.attempt_count = ...
            attemptCount(bestThetaIndex, bestAzimuthIndex);

        best.standard_error = ...
            standardError(bestThetaIndex, bestAzimuthIndex);

    end


    %% Assemble result structure

    results = struct();

    results.theta_values = thetaValues;

    results.azimuth_values = azimuthValues;

    results.fire_times = unique(fireTimeResult, 'stable');

    results.attempt_fire_times = fireTimeResult;

    results.hit_probability = hitProbability;

    results.hit_count = hitCount;

    % Denominator for hit_probability: valid trajectories only.
    results.trial_count = trialCount;

    results.standard_error = standardError;

    results.attempt_count = attemptCount;

    results.reached_podium_count = reachedPodiumCount;

    results.valid_trajectory_count = validTrajectoryCount;

    results.outside_arena_count = outsideArenaCount;

    results.obstacle_collision_count = obstacleBlockedCount;

    results.obstacle_contact_count = obstacleContactCount;

    results.no_impact_count = noImpactCount;

    results.evaluated_count = evaluatedCount;

    results.shot_results = shotResults;

    results.impact_positions = impactPositions;

    results.all_impact_positions = allImpactPositions;

    results.convergence = convergence;

    results.best = best;

    results.pooled_hit_probability = NaN;

    if validTotal > 0

        results.pooled_hit_probability = ...
            sum(hitCount(:)) / validTotal;

    end


    %% Record experiment configuration

    results.configuration = struct();

    results.configuration.seed = cfg.monteCarlo_seed;

    results.configuration.num_valid_trajectories_target = ...
        targetValidTrajectories;

    results.configuration.num_valid_trajectories_collected = ...
        validTotal;

    results.configuration.max_attempts = maxAttempts;

    results.configuration.total_attempts = nAttempts;

    results.configuration.fire_time_range = fireTimeRange;

    results.configuration.fire_time_pool = ...
        unique(fireTimeResult, 'stable');

    results.configuration.theta_values = thetaValues;

    results.configuration.azimuth_values = azimuthValues;

    results.configuration.checkpoint_interval = checkpointInterval;

    results.configuration.wind_time_origin = wind_time_origin;

    results.configuration.launcher_position = launcher_position;

    results.configuration.projectile_tspan = projectile_tspan;

    results.configuration.projectile_radius = projectile_radius;

    results.configuration.puck_radius = puckRadius;

    results.configuration.arena_radius = arenaRadius;

    results.configuration.maximum_impact_radius = ...
        maximumImpactRadius;

    results.configuration.surface_point = surface_point;

    results.configuration.surface_normal = surface_normal;

    results.configuration.podium_basis = podium_basis;

    results.configuration.obstacles = obst;


    %% Display experiment summary

    fprintf('\nMonte Carlo search completed\n');
    fprintf('----------------------------\n');

    fprintf('Total attempts:             %d\n', nAttempts);

    fprintf('Valid trajectories:         %d / %d\n', ...
        validTotal, targetValidTrajectories);

    fprintf('Successful puck hits:       %d\n', sum(hitCount(:)));

    fprintf('Impacts outside arena:      %d\n', ...
        sum(outsideArenaCount(:)));

    fprintf('Obstacle-blocked shots:     %d\n', ...
        sum(obstacleBlockedCount(:)));

    fprintf('Shots without surface impact: %d\n', ...
        sum(noImpactCount(:)));

    if validTotal > 0

        fprintf('Pooled hit probability:     %.4f\n', ...
            results.pooled_hit_probability);

        fprintf('Best estimated probability: %.4f\n', ...
            best.hit_probability);

        fprintf('Best elevation:             %.2f deg\n', ...
            best.theta_deg);

        fprintf('Best azimuth:               %.2f deg\n', ...
            best.azimuth_deg);

        fprintf('Best configuration samples: %d\n', ...
            best.trial_count);

        fprintf('Best-configuration standard error: %.5f\n', ...
            best.standard_error);

    else

        fprintf('\nNo valid trajectories were found.\n');

        fprintf(['The candidate angle grid did not produce an ' ...
            'acceptable arena impact within the attempt limit.\n']);

    end

    if validTotal < targetValidTrajectories

        fprintf('\nWARNING: Valid trajectory target was not reached.\n');

        fprintf('Shortfall: %d trajectories\n', ...
            targetValidTrajectories - validTotal);

    end

end
