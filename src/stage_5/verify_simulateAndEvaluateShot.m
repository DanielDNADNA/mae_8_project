function report = verify_simulateAndEvaluateShot()
%VERIFY_SIMULATEANDEVALUATESHOT
% Verification suite for Stage 5 single-shot evaluation.
%
% Uses the real Stage 3 projectile integrator and Stage 5 collision
% functions, with deterministic puck-state callbacks.
%
% Tests:
%   1. Stationary puck at impact location is hit.
%   2. Moving puck is queried at fireTime + impactTime.
%   3. Distant puck is missed.
%   4. Empty puck set produces a valid miss.
%   5. No surface impact prevents puck-state querying.
%   6. Obstacle collision before podium contact blocks the shot.
%   7. Clear obstacle path allows normal puck evaluation.
%   8. Obstacle collision after podium contact does not invalidate shot.
%   9. Obstacle collision without podium contact is still detected.
%
% Backward compatibility:
%   Tests 1-5 use the original 13-argument interface.
%   Tests 6-9 use the optional 14th podium_basis argument.
%
% Run from MATLAB with:
%   report = verify_simulateAndEvaluateShot();
%
% Required functions:
%   config_project
%   trajectory_data_3d
%   projectile_ode_3d
%   projectile_events
%   simulateAndEvaluateShot
%   findProjectileSurfaceImpact
%   findProjectileObstacleCollision
%   evaluateShot


    %% Configure project paths

    stage5_dir = fileparts(mfilename('fullpath'));
    src_dir = fileparts(stage5_dir);
    project_root = fileparts(src_dir);

    if ~isfolder(src_dir)
        error('Could not locate the project src directory.');
    end

    addpath(genpath(src_dir));

    rehash toolboxcache;


    %% Controlled projectile and arena setup

    cfg = config_project();

    cfg.v0 = 10;
    cfg.k = 0;
    cfg.use_wind = false;

    % Explicitly disable obstacles for the original five tests.
    % This ensures the legacy 13-argument interface is exercised.
    cfg.obst = zeros(0, 4);

    processedWindData = [];

    launchTime = datetime(2025, 11, 18, 12, 0, 0, ...
        'TimeZone', 'America/Los_Angeles');

    thetaDeg = 0;
    azimuthDeg = 0;

    launcherPosition = [0; 5; 0];

    surfacePoint = [0; 0; 0];
    surfaceNormal = [0; 1; 0];

    projectileRadius = 0.10;
    puckRadius = 0.20;

    collisionDistance = projectileRadius + puckRadius;

    fireTime = 2.5;
    fullTspan = [0, 3];


    %% Construct podium coordinate basis

    % Local u points along world +x.
    % Local v points along world -z.
    % Local normal points along world +y.
    %
    % This is an orthonormal, right-handed basis.

    ex = [1; 0; 0];
    ey = [0; 0; -1];
    n = [0; 1; 0];

    podiumBasis = [ex, ey, n];


    %% Build reference projectile impact

    [tReference, statesReference] = trajectory_data_3d( ...
        thetaDeg, azimuthDeg, cfg, processedWindData, ...
        launchTime, fullTspan, launcherPosition);

    referenceImpact = findProjectileSurfaceImpact( ...
        tReference, statesReference, ...
        surfacePoint, surfaceNormal, projectileRadius);

    assert(referenceImpact.found, ...
        ['Verification setup failed: reference projectile did not ' ...
         'reach the test surface.']);

    % Physical puck centre at the expected projectile impact location.
    targetPuckCenter = (referenceImpact.position + ...
        (puckRadius - projectileRadius) * surfaceNormal).';

    expectedPuckQueryTime = fireTime + referenceImpact.time;

    % Transform impact position into podium-local coordinates.
    localImpactPosition = podiumBasis' * ...
        (referenceImpact.position - surfacePoint);


    %% Common arguments

    common = struct();

    common.thetaDeg = thetaDeg;
    common.azimuthDeg = azimuthDeg;

    common.cfg = cfg;

    common.processedWindData = processedWindData;
    common.launchTime = launchTime;

    common.launcherPosition = launcherPosition;

    common.surfacePoint = surfacePoint;
    common.surfaceNormal = surfaceNormal;

    common.projectileRadius = projectileRadius;
    common.puckRadius = puckRadius;

    common.fireTime = fireTime;

    common.podiumBasis = podiumBasis;


    %% Scenario-independent puck callbacks

    % Stationary puck at the expected impact location.
    stationaryHitFcn = @(queryTime) targetPuckCenter;

    % Moving puck along +x at 2 m/s.
    movingPuckVelocity = [2, 0, 0];

    movingPuckFcn = @(queryTime) targetPuckCenter + ...
        movingPuckVelocity * (queryTime - expectedPuckQueryTime);

    % Stationary puck safely outside the collision radius.
    distantPuckFcn = @(queryTime) targetPuckCenter + ...
        [collisionDistance + 1, 0, 0];

    % Empty puck configuration.
    emptyPuckFcn = @(queryTime) zeros(0, 3);


    %% Configure obstacle test cases

    % Test 6: Cylinder centered around the impact path.
    % The projectile should encounter it before reaching the podium.

    obstacleBeforeImpact = [
        localImpactPosition(1), ...
        localImpactPosition(2), ...
        0.5, ...
        1.0
    ];

    % Test 7: Obstacle far away from the projectile trajectory.

    obstacleClearPath = [
        localImpactPosition(1), ...
        localImpactPosition(2) + 100, ...
        0.5, ...
        1.0
    ];

    % Test 8: Place the obstacle just beyond the podium impact position.
    %
    % Its near side is projectileRadius + 0.02 m beyond the impact
    % location. The projectile therefore encounters it shortly AFTER
    % first podium contact.

    obstacleAfterImpact = [
        localImpactPosition(1) + ...
            0.5 + projectileRadius + 0.02, ...
        localImpactPosition(2), ...
        0.5, ...
        1.0
    ];

    % Test 9: A tall obstacle on the early projectile trajectory.
    % The projectile collides before reaching the podium.
    % The deliberately short integration interval prevents podium contact.

    obstacleBeforeNoImpact = [
        1.5, ...
        0, ...
        0.3, ...
        10.0
    ];


    %% Define tests

    testNames = {
        'stationary_puck_hit'
        'moving_puck_queried_at_impact_time'
        'distant_puck_miss'
        'empty_puck_set'
        'no_surface_impact_does_not_query_pucks'
        'obstacle_before_impact_blocks_shot'
        'clear_obstacle_path_evaluates_puck'
        'obstacle_after_impact_does_not_block_shot'
        'obstacle_collision_without_surface_impact'
    };

    testFunctions = {
        @() checkStationaryHit( ...
            common, fullTspan, stationaryHitFcn, referenceImpact)

        @() checkMovingPuckTimeQuery( ...
            common, fullTspan, movingPuckFcn, targetPuckCenter, ...
            referenceImpact, expectedPuckQueryTime, collisionDistance)

        @() checkDistantPuckMiss( ...
            common, fullTspan, distantPuckFcn, collisionDistance)

        @() checkEmptyPuckSet( ...
            common, fullTspan, emptyPuckFcn)

        @() checkNoImpact(common)

        @() checkObstacleBeforeImpact( ...
            common, fullTspan, obstacleBeforeImpact, ...
            @unexpectedPuckQuery)

        @() checkClearObstaclePath( ...
            common, fullTspan, obstacleClearPath, stationaryHitFcn)

        @() checkObstacleAfterImpact( ...
            common, fullTspan, obstacleAfterImpact, ...
            stationaryHitFcn, referenceImpact)

        @() checkObstacleWithoutSurfaceImpact( ...
            common, obstacleBeforeNoImpact, @unexpectedPuckQuery)
    };


    %% Run tests

    nTests = numel(testFunctions);

    passed = false(nTests, 1);
    details = cell(nTests, 1);

    fprintf('\nStage 5 single-shot verification\n');
    fprintf('--------------------------------\n');

    for k = 1:nTests

        [passed(k), details{k}] = runCheck(testFunctions{k});

        if passed(k)

            fprintf('[PASS] %s\n', testNames{k});

        else

            fprintf('[FAIL] %s\n', testNames{k});
            fprintf('       %s\n', details{k});

        end

    end


    %% Display summary

    report = table( ...
        testNames, passed, details, ...
        'VariableNames', {'Test', 'Passed', 'Details'});

    fprintf('\nVerification results\n');
    fprintf('--------------------\n');

    disp(report);

    nPassed = sum(passed);

    fprintf('\nStage 5 single-shot verification: %d/%d tests passed.\n', ...
        nPassed, nTests);

    if nPassed == nTests

        fprintf('All simulateAndEvaluateShot checks passed.\n');

    else

        warning('verify_simulateAndEvaluateShot:Failures', ...
            '%d of %d verification checks failed.', ...
            nTests - nPassed, nTests);

    end

end


%% SHARED HELPER: RUN SHOT

function result = runShot(common, tspan, puckStateFcn, podiumBasis)
%RUNSHOT Call the function under test.
%
% When podiumBasis is omitted, the original 13-argument interface is used.
% When supplied, the new 14-argument interface is used.

    if nargin < 4 || isempty(podiumBasis)

        result = simulateAndEvaluateShot( ...
            common.thetaDeg, common.azimuthDeg, common.cfg, ...
            common.processedWindData, common.launchTime, tspan, ...
            common.launcherPosition, common.surfacePoint, ...
            common.surfaceNormal, common.projectileRadius, ...
            common.puckRadius, common.fireTime, puckStateFcn);

    else

        result = simulateAndEvaluateShot( ...
            common.thetaDeg, common.azimuthDeg, common.cfg, ...
            common.processedWindData, common.launchTime, tspan, ...
            common.launcherPosition, common.surfacePoint, ...
            common.surfaceNormal, common.projectileRadius, ...
            common.puckRadius, common.fireTime, puckStateFcn, ...
            podiumBasis);

    end

end


%% TEST 1: STATIONARY PUCK HIT

function checkStationaryHit(common, tspan, puckStateFcn, referenceImpact)

    result = runShot(common, tspan, puckStateFcn);

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected status "evaluated".');

    assert(result.impact.found, ...
        'Expected projectile to reach the surface.');

    assert(result.hit, ...
        'Expected stationary puck to be hit.');

    assert(result.collision.nearestClearance <= 0, ...
        'Expected nonpositive collision clearance.');

    assert(abs(result.impact.time - referenceImpact.time) < 1e-7, ...
        'Impact time differs from reference.');

    assert(norm(result.impact.position - referenceImpact.position) < 1e-6, ...
        'Impact position differs from reference.');

end


%% TEST 2: MOVING PUCK QUERY TIME

function checkMovingPuckTimeQuery(common, tspan, puckStateFcn, ...
    targetPuckCenter, referenceImpact, expectedQueryTime, collisionDistance)

    puckPositionAtFire = puckStateFcn(common.fireTime);

    distanceAtFire = norm( ...
        puckPositionAtFire(1, :) - referenceImpact.position.');

    assert(distanceAtFire > collisionDistance, ...
        'Test setup error: puck should not overlap at firing time.');

    puckPositionAtImpact = puckStateFcn(expectedQueryTime);

    assert(norm(puckPositionAtImpact(1, :) - targetPuckCenter) < 1e-10, ...
        'Test setup error: puck should be at the target at impact time.');

    result = runShot(common, tspan, puckStateFcn);

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected status "evaluated".');

    assert(result.hit, ...
        'Expected moving puck to be hit at impact time.');

    assert(abs(result.puckQueryTime - expectedQueryTime) < 1e-7, ...
        'Puck was not queried at fireTime + impactTime.');

end


%% TEST 3: DISTANT PUCK MISS

function checkDistantPuckMiss(common, tspan, puckStateFcn, collisionDistance)

    result = runShot(common, tspan, puckStateFcn);

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected status "evaluated".');

    assert(~result.hit, ...
        'Distant puck was incorrectly reported as hit.');

    assert(result.collision.nearestClearance > 0, ...
        'Expected positive clearance.');

    assert(result.collision.nearestDistance > collisionDistance, ...
        'Nearest puck should lie outside the collision radius.');

end


%% TEST 4: EMPTY PUCK SET

function checkEmptyPuckSet(common, tspan, puckStateFcn)

    result = runShot(common, tspan, puckStateFcn);

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected status "evaluated".');

    assert(~result.hit, ...
        'Empty puck set cannot produce a hit.');

    assert(isempty(result.collision.distances), ...
        'Expected empty distance array.');

    assert(isinf(result.collision.nearestDistance), ...
        'Expected nearestDistance = Inf.');

    assert(isnan(result.collision.nearestPuckIndex), ...
        'Expected nearestPuckIndex = NaN.');

end


%% TEST 5: NO SURFACE IMPACT

function checkNoImpact(common)

    shortTspan = [0, 0.01];

    result = runShot(common, shortTspan, @unexpectedPuckQuery);

    assert(strcmp(result.status, 'no_surface_impact'), ...
        'Expected status "no_surface_impact".');

    assert(~result.hit, ...
        'Shot without surface contact cannot be a hit.');

    assert(~result.impact.found, ...
        'Expected impact.found to be false.');

end


%% TEST 6: OBSTACLE BEFORE PODIUM CONTACT

function checkObstacleBeforeImpact( ...
    common, tspan, obst, puckStateFcn)

    testCommon = common;
    testCommon.cfg.obst = obst;

    result = runShot( ...
        testCommon, tspan, puckStateFcn, common.podiumBasis);

    assert(result.impact.found, ...
        'Test setup error: podium contact should occur.');

    assert(result.obstacleCollision.found, ...
        'Expected projectile-obstacle collision.');

    assert(result.obstacleCollision.time < result.impact.time, ...
        'Obstacle collision should precede podium contact.');

    assert(result.obstacleBlockedShot, ...
        'Obstacle collision should block the shot.');

    assert(strcmp(result.status, 'obstacle_collision'), ...
        'Expected status "obstacle_collision".');

    assert(~result.hit, ...
        'Obstacle-blocked shot must not count as a puck hit.');

    assert(isempty(result.collision), ...
        'Puck collision evaluation should not have occurred.');

    assert(isnan(result.puckQueryTime), ...
        'Puck state should not have been queried.');

end


%% TEST 7: CLEAR OBSTACLE PATH

function checkClearObstaclePath( ...
    common, tspan, obst, puckStateFcn)

    testCommon = common;
    testCommon.cfg.obst = obst;

    result = runShot( ...
        testCommon, tspan, puckStateFcn, common.podiumBasis);

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected normal evaluation with a clear obstacle path.');

    assert(~result.obstacleBlockedShot, ...
        'Clear obstacle path should not block the shot.');

    assert(~result.obstacleCollision.found, ...
        'Unexpected obstacle collision.');

    assert(result.hit, ...
        'Expected stationary puck to be hit.');

    assert(~isempty(result.collision), ...
        'Expected puck collision evaluation.');

end


%% TEST 8: OBSTACLE AFTER PODIUM CONTACT

function checkObstacleAfterImpact( ...
    common, tspan, obst, puckStateFcn, referenceImpact)

    testCommon = common;
    testCommon.cfg.obst = obst;

    result = runShot( ...
        testCommon, tspan, puckStateFcn, common.podiumBasis);

    assert(result.impact.found, ...
        'Expected podium contact.');

    assert(result.obstacleCollision.found, ...
        'Expected a later obstacle collision in the supplied trajectory.');

    assert(result.obstacleCollision.time > result.impact.time, ...
        'Test setup error: obstacle collision should occur after podium contact.');

    assert(~result.obstacleBlockedShot, ...
        'Post-impact obstacle collision must not block the completed shot.');

    assert(strcmp(result.status, 'evaluated'), ...
        'Expected normal puck evaluation.');

    assert(result.hit, ...
        'Expected stationary puck to be hit.');

    assert(abs(result.puckQueryTime - ...
        (common.fireTime + referenceImpact.time)) < 1e-7, ...
        'Puck query time is incorrect.');

end


%% TEST 9: OBSTACLE COLLISION WITHOUT PODIUM CONTACT

function checkObstacleWithoutSurfaceImpact( ...
    common, obst, puckStateFcn)

    testCommon = common;
    testCommon.cfg.obst = obst;

    shortTspan = [0, 0.2];

    result = runShot( ...
        testCommon, shortTspan, puckStateFcn, common.podiumBasis);

    assert(~result.impact.found, ...
        'Test setup error: podium contact should not occur.');

    assert(result.obstacleCollision.found, ...
        'Expected collision with the obstacle.');

    assert(result.obstacleBlockedShot, ...
        'Obstacle collision should be classified as failure.');

    assert(strcmp(result.status, 'obstacle_collision'), ...
        'Expected status "obstacle_collision".');

    assert(isnan(result.puckQueryTime), ...
        'Puck state should not have been queried.');

end


%% CALLBACK THAT MUST NEVER BE CALLED

function puckPositions = unexpectedPuckQuery(~)

    error('verify_simulateAndEvaluateShot:UnexpectedPuckQuery', ...
        'Puck state was queried when evaluation should have terminated.');

end


%% SHARED TEST EXECUTION

function [passed, detail] = runCheck(checkFunction)

    try

        checkFunction();

        passed = true;
        detail = 'Passed';

    catch ME

        passed = false;
        detail = ME.message;

    end

end