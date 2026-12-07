
function scenario = prepareScenarioC(cfg)
%PREPARESCENARIOC Initialize Scenario C for Stage 5.
%
% Uses simulateStage5ScenarioC and exposes all puck centers through
% a world-coordinate state callback.

    %% 1. Validate required Stage 5 configuration

    requiredFields = { ...
        'stage5', ...
        'arena_center', ...
        'launcher_hori_dist', ...
        'launcher_vert_dist', ...
        'bearing_deg', ...
        'monteCarlo_fire_time_range'};

    for k = 1:numel(requiredFields)

        field = requiredFields{k};

        if ~isfield(cfg,field)
            error('Missing configuration: cfg.%s',field);
        end

    end

    if ~isfield(cfg.stage5,'scenarioC')
        error('Missing cfg.stage5.scenarioC.');
    end

    if ~isfield(cfg.stage5,'maxFlightTime')
        error('Missing cfg.stage5.maxFlightTime.');
    end

    c = cfg.stage5.scenarioC;

    %% 2. Extract scenario parameters

    arenaRadius = c.arenaRadius;
    puckRadius = c.puckRadius;

    numPucks = c.numPucks;

    podiumTiltDeg = c.podiumTiltDeg;
    downhillAzimuthDeg = c.downhillAzimuthDeg;

    gravityAlongSlope = ...
        c.gravity*sind(podiumTiltDeg);

    arenaCenter = cfg.arena_center(:);

    fireTimeRange = cfg.monteCarlo_fire_time_range;

    maxFlightTime = cfg.stage5.maxFlightTime;

    %% 3. Determine required simulation duration

    % The state callback must remain valid until the latest possible
    % projectile impact.

    requiredEndTime = fireTimeRange(2)+maxFlightTime;

    % Add one recording interval to ensure the last permitted query
    % remains inside the recorded simulation history.

    minimumSimulationDuration = ...
        requiredEndTime+c.recordTimeStep;

    simulationDuration = max( ...
        c.simulationDuration, ...
        minimumSimulationDuration);

    % Ensure the duration ends on a recording interval.
    simulationDuration = ...
        ceil(simulationDuration/c.recordTimeStep) * ...
        c.recordTimeStep;

    %% 4. Prepare Stage 5 simulation configuration

    simulationCfg = cfg;

    simulationCfg.stage5.scenarioC.simulationDuration = ...
        simulationDuration;

    fprintf('\nInitializing Scenario C...\n');

    fprintf('Pucks: %d\n',numPucks);

    fprintf('Arena radius: %.3f m\n',arenaRadius);

    fprintf('Podium tilt: %.2f degrees\n',podiumTiltDeg);

    fprintf('Gravity along slope: %.5f m/s^2\n', ...
        gravityAlongSlope);

    fprintf('Puck simulation duration: %.3f s\n', ...
        simulationDuration);

    %% 5. Run multi-puck simulation

    [S,diagnostics] = simulateStage5ScenarioC(simulationCfg);

    %% 6. Define tilted podium geometry

    [~,B] = puckPositionsToWorld( ...
        [0,0], ...
        arenaCenter, ...
        podiumTiltDeg, ...
        downhillAzimuthDeg);

    surfacePoint = arenaCenter;

    surfaceNormal = B.n(:);

    podiumBasis = [ ...
        B.ex(:), ...
        B.ey(:), ...
        B.n(:)];

    %% 7. Construct all-puck state callback

    puckStateFcn = @(queryTime) getPuckCentersAtTime( ...
        S, ...
        queryTime, ...
        arenaRadius, ...
        puckRadius, ...
        arenaCenter, ...
        podiumTiltDeg, ...
        downhillAzimuthDeg, ...
        gravityAlongSlope);

    %% 8. Define launcher position

    launcherDirection = [ ...
        cosd(cfg.bearing_deg);
        0;
        sind(cfg.bearing_deg)];

    launcherPosition = ...
        surfacePoint + ...
        cfg.launcher_hori_dist*launcherDirection + ...
        cfg.launcher_vert_dist*surfaceNormal;

    %% 9. Verify state callback

    testTimes = unique([ ...
        0, ...
        mean(fireTimeRange), ...
        requiredEndTime]);

    for k = 1:numel(testTimes)

        centers = puckStateFcn(testTimes(k));

        if ~isequal(size(centers),[numPucks,3]) || ...
                any(~isfinite(centers(:)))

            error(['Scenario C callback returned invalid puck ' ...
                'positions at t = %.4f s.'],testTimes(k));

        end

    end

    %% 10. Assemble common Stage 5 scenario interface

    scenario = struct();

    scenario.name = "C";

    scenario.numPucks = numPucks;

    scenario.arenaRadius = arenaRadius;
    scenario.puckRadius = puckRadius;

    scenario.projectileRadius = cfg.projectile_radius;

    scenario.arenaCenter = arenaCenter;

    scenario.surfacePoint = surfacePoint;
    scenario.surfaceNormal = surfaceNormal;
    scenario.podiumBasis = podiumBasis;

    scenario.launcherPosition = launcherPosition;

    % Scenario C has no fixed obstacles. Puck-puck and wall
    % collisions are handled within its puck simulation.

    scenario.obstacles = zeros(0,4);

    scenario.puckStateFcn = puckStateFcn;

    scenario.fireTimeRange = fireTimeRange;

    scenario.projectileTspan = [0,maxFlightTime];

    %% 11. Retain simulation output and diagnostics

    scenario.puckHistory = S;

    scenario.puckDiagnostics = diagnostics;

    scenario.gravityAlongSlope = gravityAlongSlope;

    scenario.podiumTiltDeg = podiumTiltDeg;

    scenario.downhillAzimuthDeg = downhillAzimuthDeg;

    scenario.puckSimulationEndTime = S.t(end);

    fprintf('\nScenario C initialized successfully.\n');

    fprintf('Pucks: %d\n',numPucks);

    fprintf('Wall collisions: %d\n', ...
        diagnostics.wallCollisionCount);

    fprintf('Puck-puck collision impulses: %d\n', ...
        diagnostics.pairCollisionCount);

    fprintf('Recorded states: %d\n', ...
        diagnostics.recordCount);

end
