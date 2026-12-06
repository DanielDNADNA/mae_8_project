
clear;
clc;
close all;

%% 1. Project setup

stage5_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(stage5_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));
addpath(stage5_dir);

cfg = config_project();

stage_3_dir = cfg.stage_3;

if ~isfolder(stage_3_dir)
    error('Stage 3 directory not found: %s', stage_3_dir);
end

addpath(genpath(stage_3_dir));


%% 2. Load and process weather data

wind_csv_path = fullfile(project_root, 'data', 'wind_data.csv');

if ~isfile(wind_csv_path)
    error('Wind CSV file not found: %s', wind_csv_path);
end

t_interval = ["18T00", "19T23"];

wind_data = load_api(wind_csv_path, t_interval);

if height(wind_data) ~= 48
    warning('Expected 48 hourly observations, received %d.', ...
        height(wind_data));
end

processed_wind_data = process_wind_data(wind_data);
processed_wind_data = sortrows(processed_wind_data, 'time');

fprintf('Loaded %d hourly wind observations.\n', ...
    height(processed_wind_data));


%% 3. Define podium geometry

% Obtain the podium coordinate basis from the existing transformation.

[~, B] = puckPositionsToWorld( ...
    [0 0], cfg.arena_center, 0, 0);

surface_point = cfg.arena_center(:);
surface_normal = B.n(:);

podium_basis = [ ...
    B.ex(:), ...
    B.ey(:), ...
    B.n(:)];

fprintf('\nPodium geometry initialized.\n');

fprintf('Surface normal: [%.3f, %.3f, %.3f]\n', ...
    surface_normal);


%% 4. Define launcher position

% Horizontal direction from arena center toward the launcher.

launcher_direction = [
    cosd(cfg.bearing_deg);
    0;
    sind(cfg.bearing_deg)
];

launcher_position = ...
    cfg.arena_center(:) + ...
    cfg.launcher_hori_dist * launcher_direction + ...
    cfg.launcher_vert_dist * surface_normal;


%% 5. Define projectile radius

if ~isfield(cfg, 'projectile_radius')

    error(['cfg.projectile_radius must be defined ' ...
        'in config_project.m.']);

end

projectile_radius = cfg.projectile_radius;


%% 6. Validate initial projectile position

initial_clearance = dot( ...
    launcher_position - surface_point, surface_normal) ...
    - projectile_radius;

fprintf('\nLauncher position: [%.3f, %.3f, %.3f] m\n', ...
    launcher_position);

fprintf('Initial projectile clearance: %.3f m\n', ...
    initial_clearance);

assert(initial_clearance > 0, ...
    'Projectile does not start above the podium surface.');



%% 7. Initialize and simulate interacting pucks

numPucks = 25;
puckSeed = 1965;

puckTimeStep = 0.005;

% Maximum projectile flight time, used to determine puck simulation length.
max_flight_time = 10;

multiPuckFireTimeRange = [0, 100];

simulationEndTime = ...
    multiPuckFireTimeRange(2) + max_flight_time;

effectiveRadius = cfg.arena_rad-cfg.puck_rad;

% Resolve fixed obstacle geometry.
if isfield(cfg,'obst') && ~isempty(cfg.obst)
    puckObstacles = cfg.obst;
else
    puckObstacles = zeros(0,4);
end

% Preserve the original initial conditions of puck 1.
p0 = cfg.puck_initial_pos(:).';

v0vec = cfg.puck_v0*[ ...
    cosd(cfg.puck_deg0), ...
    sind(cfg.puck_deg0)];

% Verify that puck 1 does not begin inside a fixed obstacle.
for j = 1:size(puckObstacles,1)

    d = norm(p0-puckObstacles(j,1:2));

    if d < puckObstacles(j,3)+cfg.puck_rad+0.02
        error('Initial position of puck 1 is too close to obstacle %d.',j);
    end

end

%% 7A. Generate nonoverlapping initial conditions

previousRng = rng;
rng(puckSeed,'twister');

puckInitialPositions = zeros(numPucks,2);
puckInitialVelocities = zeros(numPucks,2);

puckInitialPositions(1,:) = p0;
puckInitialVelocities(1,:) = v0vec;

minimumSeparation = 2.5*cfg.puck_rad;
obstacleMargin = 0.02;

for i = 2:numPucks

    accepted = false;

    for attempt = 1:10000

        r = effectiveRadius*sqrt(rand);
        angle = 2*pi*rand;

        candidate = r*[cos(angle),sin(angle)];

        % Avoid overlapping previously placed pucks.
        distances = vecnorm( ...
            puckInitialPositions(1:i-1,:)-candidate,2,2);

        separatedFromPucks = all(distances >= minimumSeparation);

        % Avoid initial overlap with fixed obstacles.
        if isempty(puckObstacles)

            separatedFromObstacles = true;

        else

            obstacleDistances = vecnorm( ...
                puckObstacles(:,1:2)-candidate,2,2);

            requiredDistances = ...
                puckObstacles(:,3)+cfg.puck_rad+obstacleMargin;

            separatedFromObstacles = ...
                all(obstacleDistances >= requiredDistances);

        end

        if separatedFromPucks && separatedFromObstacles

            puckInitialPositions(i,:) = candidate;
            accepted = true;
            break;

        end

    end

    if ~accepted
        rng(previousRng);
        error('Could not place puck %d without initial overlap.',i);
    end

    % Identical initial speed, independently randomized direction.
    direction = 2*pi*rand;

    puckInitialVelocities(i,:) = cfg.puck_v0*[ ...
        cos(direction),sin(direction)];

end

rng(previousRng);

%% 7B. Run the interacting multi-puck simulation

fprintf('\nGenerating %d interacting puck trajectories...\n',numPucks);

[S,puckDiagnostics] = simulateMultiplePucks( ...
    cfg.arena_rad, ...
    cfg.puck_rad, ...
    puckInitialPositions, ...
    puckInitialVelocities, ...
    simulationEndTime, ...
    puckTimeStep, ...
    puckObstacles);

puckTime = S.t;

puckStartPos = [S.X(1,:).',S.Y(1,:).'];
puckEndPos = [S.X(end,:).',S.Y(end,:).'];

% Concatenate trajectories with NaN separators for visualization.
puckPos = zeros(0,2);

for i = 1:numPucks

    if i > 1
        puckPos(end+1,:) = [NaN,NaN];
    end

    puckPos = [puckPos;S.X(:,i),S.Y(:,i)];

end

fprintf('Multi-puck simulation completed.\n');
fprintf('Pucks: %d\n',numPucks);
fprintf('Simulation duration: %.3f s\n',puckTime(end));
fprintf('Integration timestep: %.4f s\n',puckTimeStep);

fprintf('Puck-puck collision impulses: %d\n', ...
    puckDiagnostics.pairCollisionImpulseCount);

fprintf('Puck-obstacle collisions: %d\n', ...
    puckDiagnostics.obstacleCollisionCount);

fprintf('Wall collision corrections: %d\n', ...
    puckDiagnostics.wallCollisionCount);


%% 8. Initialize multiple-puck state callbacks

podium_tilt_deg = 0;
downhill_azimuth_deg = 0;
gravity_along_slope = 0;

% All-puck callback used by Monte Carlo.
% getPuckCentersAtTime already handles N simultaneous pucks.

puck_state_fcn = @(queryTime) getPuckCentersAtTime( ...
    S, ...
    queryTime, ...
    cfg.arena_rad, ...
    cfg.puck_rad, ...
    cfg.arena_center, ...
    podium_tilt_deg, ...
    downhill_azimuth_deg, ...
    gravity_along_slope);

% Separate single-column history for the existing calibration solver.
SFirst = S;

SFirst.X = S.X(:,1);
SFirst.Y = S.Y(:,1);

SFirst.VX = S.VX(:,1);
SFirst.VY = S.VY(:,1);

calibration_puck_state_fcn = @(queryTime) getPuckCentersAtTime( ...
    SFirst, ...
    queryTime, ...
    cfg.arena_rad, ...
    cfg.puck_rad, ...
    cfg.arena_center, ...
    podium_tilt_deg, ...
    downhill_azimuth_deg, ...
    gravity_along_slope);

%% 8A. Verify multi-puck callback

testQueryTime = min(50,puckTime(end));

testCenters = puck_state_fcn(testQueryTime);

if ~isequal(size(testCenters),[numPucks,3])
    error('Expected %d-by-3 puck positions; received %d-by-%d.', ...
        numPucks,size(testCenters,1),size(testCenters,2));
end

if any(~isfinite(testCenters(:)))
    error('Multi-puck callback returned non-finite positions.');
end

fprintf('\nMulti-puck state callback verified.\n');
fprintf('Puck-position matrix: %d x %d\n', ...
    size(testCenters,1),size(testCenters,2));
fprintf('Query time: %.3f s\n',testQueryTime);


%% 9. Configure projectile timing

% Time zero of the puck simulation corresponds to this calendar time.
% Each shot's wind timestamp is offset by its sampled firing time.

wind_time_origin = datetime(2025, 11, 18, 12, 0, 0, ...
    'TimeZone', 'America/Los_Angeles');

projectile_tspan = [0, max_flight_time];

%% Check puck simulation coverage

latestRequiredPuckTime = ...
    multiPuckFireTimeRange(2)+max_flight_time;

if latestRequiredPuckTime > S.t(end)

    error(['Puck simulation ends at %.3f s, but query times ' ...
        'may extend to %.3f s.'], ...
        S.t(end),latestRequiredPuckTime);

end


%% 10. Calibrate launch angles toward arena center

% Use the midpoint of the firing-time interval as the reference time.


%% 10. Calibrate launch angles toward the moving puck

% Use the midpoint of the firing-time interval as the reference time.

reference_fire_time = mean(multiPuckFireTimeRange);


%% 10A. First find an arena-center solution

% This provides a reasonable initial guess for the interception solver.

center_calibration = findArenaCenterLaunchAngles( ...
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


%% 10B. Refine angles to intercept the moving puck

calibration = findPuckInterceptionAngles( ...
    cfg, ...
    processed_wind_data, ...
    wind_time_origin, ...
    projectile_tspan, ...
    launcher_position, ...
    surface_point, ...
    surface_normal, ...
    projectile_radius, ...
    podium_basis, ...
    calibration_puck_state_fcn, ...
    reference_fire_time, ...
    center_calibration.theta_deg, ...
    center_calibration.azimuth_deg);

%% 12. Configure final multi-puck Monte Carlo experiment

cfgMultiPuck = cfg;

% Broad angular coverage rather than focusing exclusively
% on the original puck's calibrated interception.

multiThetaValues = unique([ ...
    65:5:90, calibration.theta_deg], 'stable');

multiAzimuthValues = unique([ ...
    0:30:330, calibration.azimuth_deg], 'stable');

cfgMultiPuck.monteCarlo_theta_values = multiThetaValues;
cfgMultiPuck.monteCarlo_fire_time_range = ...
    multiPuckFireTimeRange;
cfgMultiPuck.monteCarlo_azimuth_values = multiAzimuthValues;

% Explore the full firing-time interval.
cfgMultiPuck.monteCarlo_fire_time_range = [0, 100];

% Obtain approximately two valid samples per configuration.
nConfigurations = ...
    numel(multiThetaValues) * numel(multiAzimuthValues);

cfgMultiPuck.monteCarlo_num_valid_trajectories = ...
    2 * nConfigurations;

cfgMultiPuck.monteCarlo_max_attempts = 600;

% Retain the original obstacle configuration.
if ~isfield(cfgMultiPuck, 'obst') || isempty(cfgMultiPuck.obst)
    error('Obstacle configuration is missing.');
end

fprintf('\nMulti-puck experiment configuration\n');
fprintf('-----------------------------------\n');

fprintf('Pucks: %d\n', numPucks);
fprintf('Elevation configurations: %d\n', numel(multiThetaValues));
fprintf('Azimuth configurations: %d\n', numel(multiAzimuthValues));
fprintf('Total configurations: %d\n', nConfigurations);
fprintf('Firing-time interval: %.1f to %.1f s\n', ...
    cfgMultiPuck.monteCarlo_fire_time_range);
fprintf('Target valid trajectories: %d\n', ...
    cfgMultiPuck.monteCarlo_num_valid_trajectories);
fprintf('Maximum attempts: %d\n', ...
    cfgMultiPuck.monteCarlo_max_attempts);
fprintf('Obstacles: %d\n', size(cfgMultiPuck.obst,1));


%% 13. Run multi-puck Monte Carlo experiment

fprintf('\n====================================\n');
fprintf('MULTI-PUCK MONTE CARLO EXPERIMENT\n');
fprintf('====================================\n');

resultsMultiPuck = runMonteCarloSearch( ...
    cfgMultiPuck, ...
    processed_wind_data, ...
    wind_time_origin, ...
    projectile_tspan, ...
    launcher_position, ...
    surface_point, ...
    surface_normal, ...
    projectile_radius, ...
    puck_state_fcn, ...
    podium_basis);

resultsMultiPuck.calibration = calibration;


%% 14. Summarize multi-puck results

T = resultsMultiPuck.shot_results;

fprintf('\n====================================\n');
fprintf('MULTI-PUCK RESULTS\n');
fprintf('====================================\n');

fprintf('Pucks simulated: %d\n', numPucks);

fprintf('Total attempts: %d\n', height(T));

fprintf('Valid trajectories: %d\n', ...
    sum(T.ValidTrajectory));

fprintf('Obstacle-blocked trajectories: %d\n', ...
    sum(T.ObstacleBlocked));

fprintf('Successful hits: %d\n', ...
    sum(T.Hit));

validClearances = T.NearestClearance_m( ...
    T.ValidTrajectory & isfinite(T.NearestClearance_m));

if ~isempty(validClearances)

    fprintf('Minimum clearance: %.4f m\n', ...
        min(validClearances));

    fprintf('Median clearance: %.4f m\n', ...
        median(validClearances));

end

% Display the successful shots.
successfulShots = T(T.Hit, :);

if ~isempty(successfulShots)

    fprintf('\nSuccessful projectile shots:\n');

    disp(successfulShots(:, { ...
        'Elevation_deg', ...
        'Azimuth_deg', ...
        'FireTime_s', ...
        'ImpactTime_s', ...
        'NearestPuckDistance_m', ...
        'NearestClearance_m'}));

else

    fprintf('\nNo successful hits were recorded.\n');

end


%% 14A. Estimate occupancy across multiple initial configurations

fprintf('\n====================================\n');
fprintf('MULTI-REALIZATION PUCK OCCUPANCY\n');
fprintf('====================================\n');

%% 1. Determine arrival-time interval

validFlightTimes = T.ImpactTime_s( ...
    T.ValidTrajectory & isfinite(T.ImpactTime_s));

if isempty(validFlightTimes)
    error('No valid projectile flight times are available.');
end

nominalFlightTime = median(validFlightTimes);

arrivalTimeRange = ...
    multiPuckFireTimeRange + nominalFlightTime;

fprintf('Median projectile flight time: %.4f s\n', ...
    nominalFlightTime);

fprintf('Arrival-time range: %.3f to %.3f s\n', ...
    arrivalTimeRange);

if arrivalTimeRange(2) > simulationEndTime

    error(['Puck simulation does not cover the occupancy ' ...
        'arrival-time interval.']);

end

%% 2. Occupancy estimator settings

occupancyTimeSampleStep = 0.05;
occupancyGridStep = 0.10;
occupancyTimeBinWidth = 5.0;

% Initial pilot ensemble size.
% Uniform includes the existing baseline simulation.
% Clustered requires six new simulations.

numOccupancyRealizations = 6;

%% 3. Uniform baseline ensemble

uniformAdditionalSeeds = ...
    (puckSeed+1):(puckSeed+numOccupancyRealizations-1);

fprintf('\n------------------------------------\n');
fprintf('UNIFORM INITIAL-CONDITION ENSEMBLE\n');
fprintf('------------------------------------\n');

[occupancyUniform,occupancyDiagnosticsUniform] = ...
    runPuckOccupancyEnsemble( ...
        cfgMultiPuck, ...
        numPucks, ...
        "uniform", ...
        NaN, ...
        uniformAdditionalSeeds, ...
        S, ...
        puckSeed, ...
        puckDiagnostics, ...
        simulationEndTime, ...
        puckTimeStep, ...
        puckObstacles, ...
        projectile_radius, ...
        arrivalTimeRange, ...
        occupancyTimeSampleStep, ...
        occupancyGridStep, ...
        occupancyTimeBinWidth);

%% 4. Clustered initial-condition ensemble

% The 24 additional pucks are initialized within this radius
% of puck 1's prescribed initial position.

clusterRadius = 3.0;

clusteredSeeds = ...
    puckSeed+1000+(0:numOccupancyRealizations-1);

fprintf('\n------------------------------------\n');
fprintf('CLUSTERED INITIAL-CONDITION ENSEMBLE\n');
fprintf('------------------------------------\n');

fprintf('Cluster radius: %.2f m\n',clusterRadius);

[occupancyClustered,occupancyDiagnosticsClustered] = ...
    runPuckOccupancyEnsemble( ...
        cfgMultiPuck, ...
        numPucks, ...
        "clustered", ...
        clusterRadius, ...
        clusteredSeeds, ...
        [], ...
        [], ...
        [], ...
        simulationEndTime, ...
        puckTimeStep, ...
        puckObstacles, ...
        projectile_radius, ...
        arrivalTimeRange, ...
        occupancyTimeSampleStep, ...
        occupancyGridStep, ...
        occupancyTimeBinWidth);

%% 5. Compare ensemble results

[uniformBestWindowProbability,uniformBestBin] = ...
    max(occupancyUniform.maxProbabilityByTimeBin);

[clusteredBestWindowProbability,clusteredBestBin] = ...
    max(occupancyClustered.maxProbabilityByTimeBin);

fprintf('\n====================================\n');
fprintf('OCCUPANCY ENSEMBLE COMPARISON\n');
fprintf('====================================\n');

fprintf('\nUniform initialization:\n');

fprintf('Realizations: %d\n', ...
    occupancyUniform.numRealizations);

fprintf('Maximum overall occupancy: %.4f\n', ...
    occupancyUniform.maxOverallProbability);

fprintf('Best time-window occupancy: %.4f\n', ...
    uniformBestWindowProbability);

fprintf('Best window: %.1f to %.1f s\n', ...
    occupancyUniform.timeBinEdges(uniformBestBin), ...
    occupancyUniform.timeBinEdges(uniformBestBin+1));

fprintf('Best location: [%.2f, %.2f] m\n', ...
    occupancyUniform.bestLocationByTimeBin(uniformBestBin,:));


fprintf('\nClustered initialization:\n');

fprintf('Realizations: %d\n', ...
    occupancyClustered.numRealizations);

fprintf('Maximum overall occupancy: %.4f\n', ...
    occupancyClustered.maxOverallProbability);

fprintf('Best time-window occupancy: %.4f\n', ...
    clusteredBestWindowProbability);

fprintf('Best window: %.1f to %.1f s\n', ...
    occupancyClustered.timeBinEdges(clusteredBestBin), ...
    occupancyClustered.timeBinEdges(clusteredBestBin+1));

fprintf('Best location: [%.2f, %.2f] m\n', ...
    occupancyClustered.bestLocationByTimeBin(clusteredBestBin,:));


%% 6. Compare best temporal occupancy maps

sharedColorMaximum = max( ...
    uniformBestWindowProbability, ...
    clusteredBestWindowProbability);

if sharedColorMaximum <= 0
    sharedColorMaximum = 1;
end

figure('Name','Uniform vs Clustered Puck Occupancy', ...
    'Color','w');

tiledlayout(1,2,'TileSpacing','compact');

% Uniform ensemble

nexttile;

imagesc( ...
    occupancyUniform.uGrid, ...
    occupancyUniform.vGrid, ...
    occupancyUniform.probabilityByTimeBin(:,:,uniformBestBin));

set(gca,'YDir','normal');

axis equal tight;

xlabel('Podium local u (m)');
ylabel('Podium local v (m)');

title(sprintf('Uniform: %.1f–%.1f s', ...
    occupancyUniform.timeBinEdges(uniformBestBin), ...
    occupancyUniform.timeBinEdges(uniformBestBin+1)));

clim([0 sharedColorMaximum]);

colorbar;

% Clustered ensemble

nexttile;

imagesc( ...
    occupancyClustered.uGrid, ...
    occupancyClustered.vGrid, ...
    occupancyClustered.probabilityByTimeBin(:,:,clusteredBestBin));

set(gca,'YDir','normal');

axis equal tight;

xlabel('Podium local u (m)');
ylabel('Podium local v (m)');

title(sprintf('Clustered: %.1f–%.1f s', ...
    occupancyClustered.timeBinEdges(clusteredBestBin), ...
    occupancyClustered.timeBinEdges(clusteredBestBin+1)));

clim([0 sharedColorMaximum]);

colorbar;

colormap(turbo);


%% 7. Inspect realization diagnostics

fprintf('\nUniform realization diagnostics:\n');
disp(occupancyDiagnosticsUniform);

fprintf('\nClustered realization diagnostics:\n');
disp(occupancyDiagnosticsClustered);

%% 14B. Rank promising projectile impact locations

fprintf('\n====================================\n');
fprintf('OCCUPANCY TARGET RANKING\n');
fprintf('====================================\n');

maxCandidatesPerBin = 10;

minimumTargetSpacing = 0.50;

minimumTargetProbability = 0.01;

% Rank the uniform baseline independently.
candidateRankingUniform = rankOccupancyCandidates( ...
    occupancyUniform, ...
    cfgMultiPuck.obst, ...
    projectile_radius, ...
    maxCandidatesPerBin, ...
    minimumTargetSpacing, ...
    minimumTargetProbability);

% Rank the clustered experiment independently.
candidateRankingClustered = rankOccupancyCandidates( ...
    occupancyClustered, ...
    cfgMultiPuck.obst, ...
    projectile_radius, ...
    maxCandidatesPerBin, ...
    minimumTargetSpacing, ...
    minimumTargetProbability);

fprintf('\nTop uniform-initialization targets:\n');

disp(candidateRankingUniform( ...
    1:min(20,height(candidateRankingUniform)),:));

fprintf('\nTop clustered-initialization targets:\n');

disp(candidateRankingClustered( ...
    1:min(20,height(candidateRankingClustered)),:));


%% 14C. Test ranked targets for projectile reachability

fprintf('\n====================================\n');
fprintf('RANKED TARGET REACHABILITY SEARCH\n');
fprintf('====================================\n');

% Limit the initial search to the top candidates.
% Increase this if the first 20 candidates are unreachable.

maxCandidatesToTest = 20;

% Arrival-time refinement tolerance.
arrivalTolerance = 0.02;

% Keep the two initialization distributions separate.
candidateTables = { ...
    candidateRankingUniform, ...
    candidateRankingClustered};

ensembleNames = { ...
    'Uniform', ...
    'Clustered'};

bestReachableTargets = cell(2,1);

targetReachabilityResults = cell(2,1);

for ensembleIndex = 1:2

    candidateTable = candidateTables{ensembleIndex};

    ensembleName = ensembleNames{ensembleIndex};

    fprintf('\n------------------------------------\n');
    fprintf('%s TARGET REACHABILITY\n',upper(ensembleName));
    fprintf('------------------------------------\n');

    if isempty(candidateTable) || height(candidateTable) == 0

        fprintf('No occupancy candidates available.\n');
        continue;

    end

    numberToTest = min( ...
        maxCandidatesToTest,height(candidateTable));

    evaluations = cell(numberToTest,1);

    foundReachableTarget = false;

    for candidateIndex = 1:numberToTest

        candidate = candidateTable(candidateIndex,:);

        fprintf('\nCandidate %d of %d\n', ...
            candidateIndex,numberToTest);

        fprintf('Occupancy rank: %d\n', ...
            candidate.OverallRank);

        fprintf('Target: [%.3f, %.3f] m\n', ...
            candidate.U_m,candidate.V_m);

        fprintf('Occupancy probability: %.4f\n', ...
            candidate.OccupancyProbability);

        fprintf('Arrival window: %.3f to %.3f s\n', ...
            candidate.ArrivalStart_s, ...
            candidate.ArrivalEnd_s);

        %% Evaluate target

        evaluation = evaluateOccupancyTarget( ...
            candidate, ...
            cfgMultiPuck, ...
            processed_wind_data, ...
            wind_time_origin, ...
            projectile_tspan, ...
            launcher_position, ...
            surface_point, ...
            surface_normal, ...
            projectile_radius, ...
            podium_basis, ...
            cfgMultiPuck.obst, ...
            multiPuckFireTimeRange, ...
            nominalFlightTime, ...
            arrivalTolerance);

        evaluations{candidateIndex} = evaluation;

        %% Report result

        if evaluation.feasible

            fprintf('\nREACHABLE TARGET FOUND\n');

            fprintf('Elevation: %.4f deg\n', ...
                evaluation.theta_deg);

            fprintf('Azimuth: %.4f deg\n', ...
                evaluation.azimuth_deg);

            fprintf('Firing time: %.4f s\n', ...
                evaluation.fireTime);

            fprintf('Arrival time: %.4f s\n', ...
                evaluation.actualArrivalTime);

            fprintf('Target error: %.5f m\n', ...
                evaluation.targetError_m);

            fprintf('Occupancy: %.4f\n', ...
                evaluation.occupancyProbability);

            bestReachableTargets{ensembleIndex} = evaluation;

            foundReachableTarget = true;

            break;

        else

            fprintf('REJECTED: %s\n',evaluation.reason);

        end

    end

    targetReachabilityResults{ensembleIndex} = ...
        evaluations(1:candidateIndex);

    if ~foundReachableTarget

        fprintf('\nNo reachable target found among the top %d candidates.\n', ...
            numberToTest);

    end

end


%% 14D. Compare best reachable targets

fprintf('\n====================================\n');
fprintf('BEST REACHABLE OCCUPANCY TARGETS\n');
fprintf('====================================\n');

for ensembleIndex = 1:2

    E = bestReachableTargets{ensembleIndex};

    fprintf('\n%s initialization:\n', ...
        ensembleNames{ensembleIndex});

    if isempty(E)

        fprintf('No reachable target found.\n');

        continue;

    end

    fprintf('Target: [%.3f, %.3f] m\n', ...
        E.target_uv);

    fprintf('Occupancy probability: %.4f\n', ...
        E.occupancyProbability);

    fprintf('Firing time: %.4f s\n', ...
        E.fireTime);

    fprintf('Arrival time: %.4f s\n', ...
        E.actualArrivalTime);

    fprintf('Elevation: %.4f deg\n', ...
        E.theta_deg);

    fprintf('Azimuth: %.4f deg\n', ...
        E.azimuth_deg);

    fprintf('Target error: %.5f m\n', ...
        E.targetError_m);

end

%% 14E. Evaluate exact-arrival ensemble hit probabilities

fprintf('\n====================================\n');
fprintf('EXACT-ARRIVAL ENSEMBLE HIT PROBABILITIES\n');
fprintf('====================================\n');

ensembleData = { ...
    occupancyUniform, ...
    occupancyClustered};

ensembleLabels = { ...
    'Uniform', ...
    'Clustered'};

exactArrivalResults = cell(2,1);

for k = 1:2

    E = bestReachableTargets{k};

    if isempty(E)
        fprintf('\n%s: No reachable target.\n',ensembleLabels{k});
        continue;
    end

    exactArrivalResults{k} = evaluateEnsembleHitProbability( ...
        ensembleData{k}, ...
        E.target_uv, ...
        E.actualArrivalTime, ...
        projectile_radius, ...
        cfgMultiPuck.puck_rad);

    R = exactArrivalResults{k};

    fprintf('\n%s initialization\n',ensembleLabels{k});

    fprintf('Target: [%.3f, %.3f] m\n',R.targetUV);

    fprintf('Arrival time: %.5f s\n',R.arrivalTime);

    fprintf('Hits: %d / %d\n', ...
        R.hitCount,R.numRealizations);

    fprintf('Estimated hit probability: %.4f\n', ...
        R.hitProbability);

    fprintf('95%% Wilson interval: [%.4f, %.4f]\n', ...
        R.confidenceInterval95);

end

%% 15. Visualize multi-puck experiment

results = resultsMultiPuck;
cfg = cfgMultiPuck;

fprintf('\nGenerating multi-puck visualizations...\n');

visualizeStage5Results;

fprintf('\nMulti-puck visualization completed.\n');


%% 16. Final execution summary

fprintf('\n====================================\n');
fprintf('STAGE 5 MULTI-PUCK EXPERIMENT COMPLETE\n');
fprintf('====================================\n');

fprintf('Pucks: %d\n', numPucks);
fprintf('Configurations: %d\n', nConfigurations);
fprintf('Valid trajectories: %d\n', ...
    sum(resultsMultiPuck.valid_trajectory_count(:)));
fprintf('Successful hits: %d\n', ...
    sum(resultsMultiPuck.hit_count(:)));

fprintf('\nStage 5 execution completed.\n');
