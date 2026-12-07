
function output = runScenarioB( ...
    cfg,scenario,processed_wind_data,wind_time_origin)
%RUNSCENARIOB
% Predictive aiming strategy for Scenario B.
%
% Uses the existing single-puck interception solver and forward
% projectile evaluator. Fixed obstacle collisions are included
% in forward validation.

    fprintf('\n====================================\n');
    fprintf('SCENARIO B: INTERCEPTION WITH OBSTACLES\n');
    fprintf('====================================\n');

    %% B1. Validate scenario requirements

    if scenario.numPucks ~= 1
        error('Scenario B aiming currently requires exactly one puck.');
    end

    %% B2. Extract scenario parameters

    surface_point = scenario.surfacePoint;
    surface_normal = scenario.surfaceNormal;
    podium_basis = scenario.podiumBasis;

    launcher_position = scenario.launcherPosition;

    projectile_radius = scenario.projectileRadius;
    puck_radius = scenario.puckRadius;

    projectile_tspan = scenario.projectileTspan;

    obstacles = scenario.obstacles;

    fprintf('\nFixed obstacles: %d\n',size(obstacles,1));

    %% B3. Choose reference firing time

    reference_fire_time = mean(scenario.fireTimeRange);

    fprintf('Reference firing time: %.4f s\n', ...
        reference_fire_time);

    %% B4. Calibrate initial launch direction

    % Aim toward the arena center to obtain an initial guess.
    % Obstacle avoidance is handled during forward validation.

    fprintf('\nCalibrating initial launch direction...\n');

    center_calibration = findTargetLaunchAngles( ...
        cfg, ...
        processed_wind_data, ...
        wind_time_origin, ...
        projectile_tspan, ...
        launcher_position, ...
        surface_point, ...
        surface_normal, ...
        projectile_radius, ...
        podium_basis, ...
        reference_fire_time);

    %% B5. Generate candidate firing times

    numFireTimeSamples = 11;

    fireTimes = linspace( ...
        scenario.fireTimeRange(1), ...
        scenario.fireTimeRange(2), ...
        numFireTimeSamples);

    fireTimes = unique([fireTimes,reference_fire_time]);

    fprintf('\nFiring-time search:\n');
    fprintf('Candidate times: %d\n',numel(fireTimes));

    fprintf('Interval: %.3f to %.3f s\n', ...
        scenario.fireTimeRange);

    %% B6. Search and forward-validate interceptions

    search = searchSinglePuckInterceptions( ...
        cfg, ...
        processed_wind_data, ...
        wind_time_origin, ...
        projectile_tspan, ...
        launcher_position, ...
        surface_point, ...
        surface_normal, ...
        projectile_radius, ...
        podium_basis, ...
        scenario.puckStateFcn, ...
        puck_radius, ...
        fireTimes, ...
        center_calibration.theta_deg, ...
        center_calibration.azimuth_deg, ...
        obstacles);

    %% B7. Summarize results

    fprintf('\n====================================\n');
    fprintf('SCENARIO B RESULTS\n');
    fprintf('====================================\n');

    fprintf('Candidate firing times: %d\n', ...
        search.numCandidates);

    fprintf('Successful interception solves: %d\n', ...
        search.numCalibrated);

    fprintf('Forward-validated shots: %d\n', ...
        search.numForwardValidated);

    fprintf('Validated hits: %d\n', ...
        search.numSuccessfulHits);

    fprintf('Hit fraction among validated shots: %.4f\n', ...
        search.hitFraction);

    if ~isnan(search.representativeIndex)

        fprintf('\nRepresentative validated interception:\n');

        disp(search.results(search.representativeIndex,:));

    else

        fprintf('\nNo forward-validated interception was found.\n');

    end

    %% B8. Package results

    output = struct();

    output.calibration.center = center_calibration;

    output.search = search;

    output.summary = struct();

    output.summary.numCandidates = search.numCandidates;
    output.summary.numCalibrated = search.numCalibrated;

    output.summary.numForwardValidated = ...
        search.numForwardValidated;

    output.summary.numHits = search.numSuccessfulHits;
    output.summary.hitFraction = search.hitFraction;

    output.summary.numObstacleBlocked = sum( ...
        search.results.Status == "obstacle_collision");

    output.searchConfig.fireTimes = fireTimes;

    output.searchConfig.obstacles = obstacles;

end
