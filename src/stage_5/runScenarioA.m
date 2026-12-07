
function output = runScenarioA( ...
    cfg,scenario,processed_wind_data,wind_time_origin)
%RUNSCENARIOA
% Predictive aiming strategy for the single moving puck.

    fprintf('\n====================================\n');
    fprintf('SCENARIO A: PREDICTIVE INTERCEPTION\n');
    fprintf('====================================\n');

    %% A1. Extract scenario parameters

    surface_point = scenario.surfacePoint;
    surface_normal = scenario.surfaceNormal;
    podium_basis = scenario.podiumBasis;

    launcher_position = scenario.launcherPosition;

    projectile_radius = scenario.projectileRadius;
    puck_radius = scenario.puckRadius;

    projectile_tspan = scenario.projectileTspan;

    %% A2. Select reference firing time

    reference_fire_time = mean(scenario.fireTimeRange);

    fprintf('\nReference firing time: %.4f s\n', ...
        reference_fire_time);

    %% A3. Obtain initial launch direction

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

    %% A4. Generate candidate firing times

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

    %% A5. Search for and validate interceptions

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
        scenario.obstacles);

    %% A6. Summarize results

    fprintf('\n====================================\n');
    fprintf('SCENARIO A RESULTS\n');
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

        fprintf('\nRepresentative nominal interception:\n');

        disp(search.results(search.representativeIndex,:));

    else

        fprintf('\nNo forward-validated interception was found.\n');

    end

    %% A7. Package output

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

    output.searchConfig.fireTimes = fireTimes;

end
