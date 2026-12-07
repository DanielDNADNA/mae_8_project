
function scenario = prepareScenarioB(cfg)
%PREPARESCENARIOB Initialize Scenario B for Stage 5.
%
% Uses the existing simulateMultiplePucks simulation engine.
% Scenario B contains one puck, fixed circular obstacles, and
% a circular arena boundary.
%
% The returned scenario follows the common Stage 5 interface.

    %% 1. Validate required Stage 5 configuration

    requiredFields = { ...
        'arena_rad', ...
        'puck_rad', ...
        'puck_initial_pos', ...
        'puck_v0', ...
        'puck_deg0', ...
        'arena_center', ...
        'projectile_radius', ...
        'launcher_hori_dist', ...
        'launcher_vert_dist', ...
        'bearing_deg', ...
        'obst', ...
        'monteCarlo_fire_time_range', ...
        'stage5'};

    for k = 1:numel(requiredFields)

        field = requiredFields{k};

        if ~isfield(cfg,field)
            error('Missing Stage 5 configuration: cfg.%s',field);
        end

    end

    if ~isfield(cfg.stage5,'maxFlightTime')
        error('Missing cfg.stage5.maxFlightTime.');
    end

    if ~isfield(cfg.stage5,'puckTimeStep')
        error('Missing cfg.stage5.puckTimeStep.');
    end

    %% 2. Extract Stage 5 parameters

    arenaRadius = cfg.arena_rad;
    puckRadius = cfg.puck_rad;

    initialPosition = cfg.puck_initial_pos(:).';

    initialVelocity = cfg.puck_v0 * [ ...
        cosd(cfg.puck_deg0), ...
        sind(cfg.puck_deg0)];

    obstacles = cfg.obst;

    fireTimeRange = cfg.monteCarlo_fire_time_range;

    maxFlightTime = cfg.stage5.maxFlightTime;
    timeStep = cfg.stage5.puckTimeStep;

    %% 3. Validate simulation configuration

    validateattributes(arenaRadius,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(puckRadius,{'numeric'}, ...
        {'real','finite','scalar','positive','<',arenaRadius});

    validateattributes(initialPosition,{'numeric'}, ...
        {'real','finite','vector','numel',2});

    validateattributes(initialVelocity,{'numeric'}, ...
        {'real','finite','vector','numel',2});

    validateattributes(timeStep,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(maxFlightTime,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(fireTimeRange,{'numeric'}, ...
        {'real','finite','vector','numel',2});

    if fireTimeRange(2) <= fireTimeRange(1)
        error('Stage 5 firing-time interval must be increasing.');
    end

    validateattributes(obstacles,{'numeric'}, ...
        {'real','finite','2d','ncols',4});

    %% 4. Determine required puck simulation duration

    % The puck must remain available throughout the latest possible
    % projectile impact time.

    requiredEndTime = ...
        fireTimeRange(2) + maxFlightTime;

    % Extend by one timestep so the final permitted query remains
    % inside the simulation history rather than exactly at its endpoint.

    simulationEndTime = requiredEndTime + timeStep;

    fprintf('\nInitializing Scenario B...\n');

    fprintf('Puck simulation duration: %.3f s\n', ...
        simulationEndTime);

    fprintf('Puck simulation timestep: %.4f s\n', ...
        timeStep);

    %% 5. Simulate the puck using existing Stage 5 infrastructure

    initialPositions = initialPosition;
    initialVelocities = initialVelocity;

    [S,diagnostics] = simulateMultiplePucks( ...
        arenaRadius, ...
        puckRadius, ...
        initialPositions, ...
        initialVelocities, ...
        simulationEndTime, ...
        timeStep, ...
        obstacles);

    %% 6. Construct arbitrary-time puck state callback

    % The existing simulation returns synchronized position and
    % velocity histories. The existing world-coordinate helper
    % reconstructs the puck position and applies the podium transform.

    puckPositions = [ ...
        S.X(:,1), ...
        S.Y(:,1)];

    puckVelocities = [ ...
        S.VX(:,1), ...
        S.VY(:,1)];

    puckTimes = S.t;

    arenaCenter = cfg.arena_center(:);

    puckStateFcn = @(queryTime) puckPositionWorldAtTime( ...
        puckPositions, ...
        puckVelocities, ...
        puckTimes, ...
        queryTime, ...
        arenaCenter, ...
        0, ...
        0, ...
        puckRadius);

    %% 7. Define podium geometry

    % Scenario B uses a flat podium.

    [~,B] = puckPositionsToWorld( ...
        [0,0], ...
        arenaCenter, ...
        0, ...
        0);

    surfacePoint = arenaCenter;
    surfaceNormal = B.n(:);

    podiumBasis = [ ...
        B.ex(:), ...
        B.ey(:), ...
        B.n(:)];

    %% 8. Define launcher position

    launcherDirection = [ ...
        cosd(cfg.bearing_deg);
        0;
        sind(cfg.bearing_deg)];

    launcherPosition = ...
        surfacePoint + ...
        cfg.launcher_hori_dist*launcherDirection + ...
        cfg.launcher_vert_dist*surfaceNormal;

    %% 9. Verify puck state callback

    testTime = mean(fireTimeRange);

    testPosition = puckStateFcn(testTime);

    if ~isequal(size(testPosition),[1,3]) || ...
            any(~isfinite(testPosition(:)))

        error('Scenario B puck state callback failed verification.');

    end

    %% 10. Assemble common Stage 5 scenario interface

    scenario = struct();

    scenario.name = "B";
    scenario.numPucks = 1;

    scenario.arenaRadius = arenaRadius;
    scenario.puckRadius = puckRadius;
    scenario.projectileRadius = cfg.projectile_radius;

    scenario.arenaCenter = arenaCenter;

    scenario.surfacePoint = surfacePoint;
    scenario.surfaceNormal = surfaceNormal;
    scenario.podiumBasis = podiumBasis;

    scenario.launcherPosition = launcherPosition;

    scenario.obstacles = obstacles;

    scenario.puckStateFcn = puckStateFcn;

    scenario.fireTimeRange = fireTimeRange;

    scenario.projectileTspan = [0,maxFlightTime];

    %% 11. Retain simulation output and diagnostics

    scenario.puckHistory = S;
    scenario.puckDiagnostics = diagnostics;

    scenario.puckSimulationEndTime = simulationEndTime;

    fprintf('\nScenario B initialized successfully.\n');

    fprintf('Wall collisions: %d\n', ...
        diagnostics.wallCollisionCount);

    fprintf('Obstacle collisions: %d\n', ...
        diagnostics.obstacleCollisionCount);

    fprintf('Fixed obstacles: %d\n', ...
        size(obstacles,1));

end
