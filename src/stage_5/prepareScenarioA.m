
function scenario = prepareScenarioA(cfg)
%PREPARESCENARIOA Initialize Scenario A for Stage 5.
%
% Uses the existing analytical single-puck model and exposes
% a world-coordinate state callback for the projectile optimizer.

    %% Validate configuration

    requiredFields = { ...
        'arena_rad', ...
        'puck_rad', ...
        'puck_initial_pos', ...
        'puck_v0', ...
        'puck_deg0', ...
        'puck_bounce_max', ...
        'arena_center', ...
        'projectile_radius', ...
        'launcher_hori_dist', ...
        'launcher_vert_dist', ...
        'bearing_deg', ...
        'stage5'};

    for k = 1:numel(requiredFields)
        if ~isfield(cfg,requiredFields{k})
            error('Missing configuration: cfg.%s', ...
                requiredFields{k});
        end
    end

    stageCfg = cfg.stage5;

    %% 1. Generate the analytical puck trajectory

    initialPosition = cfg.puck_initial_pos(:).';

    initialVelocity = cfg.puck_v0*[ ...
        cosd(cfg.puck_deg0), ...
        sind(cfg.puck_deg0)];

    fprintf('\nInitializing Scenario A...\n');

    [Pos,Vel,Time] = puck( ...
        cfg.arena_rad, ...
        cfg.puck_rad, ...
        initialPosition, ...
        initialVelocity, ...
        cfg.puck_bounce_max);

    %% 2. Check temporal coverage

    requiredEndTime = ...
        cfg.monteCarlo_fire_time_range(2) + stageCfg.maxFlightTime;

    if Time(end) < requiredEndTime
        error(['Scenario A puck trajectory ends at %.3f s, ' ...
            'but Stage 5 may query until %.3f s. Increase ' ...
            'cfg.puck_bounce_max.'], ...
            Time(end),requiredEndTime);
    end

    %% 3. Define flat podium geometry

    [~,B] = puckPositionsToWorld( ...
        [0 0],cfg.arena_center,0,0);

    surfacePoint = cfg.arena_center(:);
    surfaceNormal = B.n(:);

    podiumBasis = [ ...
        B.ex(:), ...
        B.ey(:), ...
        B.n(:)];

    %% 4. Define launcher position

    launcherDirection = [ ...
        cosd(cfg.bearing_deg);
        0;
        sind(cfg.bearing_deg)];

    launcherPosition = ...
        surfacePoint + ...
        cfg.launcher_hori_dist*launcherDirection + ...
        cfg.launcher_vert_dist*surfaceNormal;

    %% 5. Define puck state callback

    puckStateFcn = @(queryTime) puckPositionWorldAtTime( ...
        Pos, ...
        Vel, ...
        Time, ...
        queryTime, ...
        cfg.arena_center, ...
        0, ...
        0, ...
        cfg.puck_rad);

    %% 6. Verify callback

    testTime = min(1,requiredEndTime);

    testPosition = puckStateFcn(testTime);

    if ~isequal(size(testPosition),[1,3]) || ...
            any(~isfinite(testPosition(:)))

        error('Scenario A puck state callback failed verification.');

    end

    %% 7. Assemble scenario interface

    scenario = struct();

    scenario.name = "A";
    scenario.numPucks = 1;

    scenario.arenaRadius = cfg.arena_rad;
    scenario.puckRadius = cfg.puck_rad;
    scenario.projectileRadius = cfg.projectile_radius;

    scenario.arenaCenter = cfg.arena_center(:);

    scenario.surfacePoint = surfacePoint;
    scenario.surfaceNormal = surfaceNormal;
    scenario.podiumBasis = podiumBasis;

    scenario.launcherPosition = launcherPosition;

    scenario.obstacles = zeros(0,4);

    scenario.puckStateFcn = puckStateFcn;

    scenario.fireTimeRange = cfg.monteCarlo_fire_time_range;

    scenario.projectileTspan = ...
        [0,stageCfg.maxFlightTime];

    % Retain the underlying analytical solution for diagnostics.
    scenario.puckHistory.Pos = Pos;
    scenario.puckHistory.Vel = Vel;
    scenario.puckHistory.Time = Time;

    scenario.initialPosition = initialPosition;
    scenario.initialVelocity = initialVelocity;

    fprintf('Scenario A initialized successfully.\n');
    fprintf('Puck simulation duration: %.3f s\n',Time(end));
    fprintf('Puck collisions simulated: %d\n',numel(Time)-1);

end
