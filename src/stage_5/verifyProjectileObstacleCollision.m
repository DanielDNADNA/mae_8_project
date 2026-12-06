function report = verifyProjectileObstacleCollision()
%VERIFYPROJECTILEOBSTACLECOLLISION
% Verification suite for findProjectileObstacleCollision.
%
% Tests:
%   1. Empty obstacle set.
%   2. Projectile passes safely beside an obstacle.
%   3. Projectile strikes the cylindrical side.
%   4. Projectile strikes the cylinder top.
%   5. Projectile passes above the obstacle.
%   6. Projectile crosses the obstacle footprint above its height.
%   7. Tangential (grazing) side contact.
%   8. Earliest collision is selected among multiple obstacles.
%   9. Collision detection works on a tilted podium.
%  10. Initial overlap is identified.
%
% Run using:
%   report = verifyProjectileObstacleCollision();
%
% Required function:
%   findProjectileObstacleCollision
%
% Obstacle format:
%   [u_center, v_center, radius, height]
%
% All obstacle coordinates are podium-local.


    %% Configure project paths

    stage5_dir = fileparts(mfilename('fullpath'));
    src_dir = fileparts(stage5_dir);
    project_root = fileparts(src_dir);

    if ~isfolder(src_dir)
        error('Could not locate the project src directory.');
    end

    addpath(genpath(src_dir));

    rehash toolboxcache;


    %% Common geometry

    surfacePoint = [0; 0; 0];
    podiumBasis = eye(3);

    projectileRadius = 0.1;

    % One cylinder centred at the origin.
    % Radius = 0.5 m, height = 1.0 m.
    obst = [0, 0, 0.5, 1.0];


    %% Define tests

    testNames = {
        'empty_obstacle_set'
        'clearance_beside_obstacle'
        'cylindrical_side_collision'
        'cylinder_top_collision'
        'passes_above_obstacle'
        'passes_over_footprint_above_height'
        'grazing_side_contact'
        'earliest_collision_multiple_obstacles'
        'tilted_podium_coordinates'
        'initial_overlap_identified'
    };

    testFunctions = {
        @() checkEmptyObstacleSet( ...
            surfacePoint, podiumBasis, projectileRadius)
        @() checkClearanceBesideObstacle( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkSideCollision( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkTopCollision( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkPassesAboveObstacle( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkPassesOverFootprint( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkGrazingContact( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
        @() checkMultipleObstacles( ...
            surfacePoint, podiumBasis, projectileRadius)
        @() checkTiltedPodium( ...
            surfacePoint, obst, projectileRadius)
        @() checkInitialOverlap( ...
            surfacePoint, podiumBasis, obst, projectileRadius)
    };


    %% Run tests

    nTests = numel(testFunctions);

    passed = false(nTests, 1);
    details = cell(nTests, 1);

    fprintf('\nProjectile-obstacle collision verification\n');
    fprintf('------------------------------------------\n');

    for k = 1:nTests

        [passed(k), details{k}] = runCheck(testFunctions{k});

        if passed(k)
            fprintf('[PASS] %s\n', testNames{k});
        else
            fprintf('[FAIL] %s\n', testNames{k});
            fprintf('       %s\n', details{k});
        end

    end


    %% Construct report

    report = table( ...
        testNames, passed, details, ...
        'VariableNames', {'Test', 'Passed', 'Details'});

    fprintf('\nVerification results\n');
    fprintf('--------------------\n');

    disp(report);

    nPassed = sum(passed);

    fprintf('\n%d/%d tests passed.\n', nPassed, nTests);

    if nPassed == nTests

        fprintf('All projectile-obstacle collision checks passed.\n');

    else

        warning('verifyProjectileObstacleCollision:Failures', ...
            '%d of %d verification tests failed.', ...
            nTests - nPassed, nTests);

    end

end


%% TEST 1: EMPTY OBSTACLE SET

function checkEmptyObstacleSet( ...
    surfacePoint, podiumBasis, projectileRadius)

    [t, states] = makeLinearTrajectory( ...
        [-2; 0; 0.5], [2; 0; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, ...
        zeros(0, 4), projectileRadius);

    assert(~collision.found, ...
        'Collision reported with no obstacles.');

end


%% TEST 2: CLEARANCE BESIDE OBSTACLE

function checkClearanceBesideObstacle( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % The cylinder has radius 0.5 and the projectile radius is 0.1.
    % The path is at y = 0.8, giving 0.2 m of clearance.

    [t, states] = makeLinearTrajectory( ...
        [-2; 0.8; 0.5], [2; 0.8; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(~collision.found, ...
        'Projectile incorrectly collided with a distant path.');

end


%% TEST 3: CYLINDRICAL SIDE COLLISION

function checkSideCollision( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % Projectile travels horizontally through the cylinder.
    %
    % Effective radius = 0.5 + 0.1 = 0.6 m.
    % Initial x = -2, velocity = 4 m/s.
    %
    % First contact occurs at x = -0.6:
    % t = (-0.6 + 2)/4 = 0.35 s.

    [t, states] = makeLinearTrajectory( ...
        [-2; 0; 0.5], [2; 0; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'Expected cylindrical side collision was not detected.');

    assert(abs(collision.time - 0.35) < 1e-8, ...
        'Side collision time is incorrect.');

    assertVectorClose( ...
        collision.position, [-0.6; 0; 0.5], 1e-8, ...
        'Side collision position is incorrect.');

    assertVectorClose( ...
        collision.obstaclePoint, [-0.5; 0; 0.5], 1e-8, ...
        'Closest obstacle point is incorrect.');

    assertVectorClose( ...
        collision.normal, [-1; 0; 0], 1e-8, ...
        'Side collision normal is incorrect.');

    assert(abs(collision.clearance) < 1e-8, ...
        'Projectile should be tangent to cylinder at contact.');

end


%% TEST 4: CYLINDER TOP COLLISION

function checkTopCollision( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % Projectile moves vertically downward through the cylinder axis.
    %
    % Cylinder top = 1.0 m.
    % Projectile radius = 0.1 m.
    % Contact occurs when projectile centre reaches z = 1.1 m.
    %
    % Initial z = 2.0 m.
    % Final z = 0.5 m.
    %
    % Contact time = (2.0 - 1.1)/1.5 = 0.6 s.

    [t, states] = makeLinearTrajectory( ...
        [0; 0; 2], [0; 0; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'Expected cylinder top collision was not detected.');

    assert(abs(collision.time - 0.6) < 1e-8, ...
        'Top collision time is incorrect.');

    assertVectorClose( ...
        collision.position, [0; 0; 1.1], 1e-8, ...
        'Top collision position is incorrect.');

    assertVectorClose( ...
        collision.obstaclePoint, [0; 0; 1], 1e-8, ...
        'Cylinder top contact point is incorrect.');

    assertVectorClose( ...
        collision.normal, [0; 0; 1], 1e-8, ...
        'Top collision normal is incorrect.');

end


%% TEST 5: PROJECTILE PASSES ABOVE OBSTACLE

function checkPassesAboveObstacle( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % Projectile descends directly above the cylinder centre,
    % but stops at z = 1.2 m.
    %
    % Its lowest point is z = 1.1 m, above the cylinder top at 1.0 m.

    [t, states] = makeLinearTrajectory( ...
        [0; 0; 2], [0; 0; 1.2]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(~collision.found, ...
        'Projectile incorrectly collided above the cylinder.');

end


%% TEST 6: CROSSES CYLINDER FOOTPRINT ABOVE ITS HEIGHT

function checkPassesOverFootprint( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % Projectile travels horizontally through the cylinder footprint
    % at z = 1.2 m.
    %
    % The projectile's lowest point is z = 1.1 m,
    % which remains above the cylinder top.

    [t, states] = makeLinearTrajectory( ...
        [-2; 0; 1.2], [2; 0; 1.2]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(~collision.found, ...
        ['Projectile incorrectly collided while passing above ' ...
         'the finite cylinder.']);

end


%% TEST 7: GRAZING SIDE CONTACT

function checkGrazingContact( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % The projectile travels parallel to the x-axis at y = 0.6.
    %
    % Cylinder radius = 0.5.
    % Projectile radius = 0.1.
    %
    % The path is exactly tangent to the expanded obstacle radius.

    [t, states] = makeLinearTrajectory( ...
        [-2; 0.6; 0.5], [2; 0.6; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'Tangential contact was not detected.');

    assert(abs(collision.time - 0.5) < 1e-7, ...
        'Grazing contact time is incorrect.');

    assert(abs(collision.clearance) < 1e-8, ...
        'Grazing clearance should be approximately zero.');

    assertVectorClose( ...
        collision.normal, [0; 1; 0], 1e-7, ...
        'Grazing collision normal is incorrect.');

end


%% TEST 8: EARLIEST COLLISION AMONG MULTIPLE OBSTACLES

function checkMultipleObstacles( ...
    surfacePoint, podiumBasis, projectileRadius)

    % Obstacle 1 is physically farther along the path.
    % Obstacle 2 is encountered first.
    %
    % This checks that the function selects the earliest collision,
    % not simply the first obstacle in the configuration matrix.

    obst = [
        1, 0, 0.5, 1.0
        0, 0, 0.5, 1.0
    ];

    [t, states] = makeLinearTrajectory( ...
        [-3; 0; 0.5], [3; 0; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'No collision detected with multiple obstacles.');

    assert(collision.obstacleIndex == 2, ...
        'Function did not select the earliest physical collision.');

    assert(abs(collision.time - 0.4) < 1e-8, ...
        'Earliest collision time is incorrect.');

end


%% TEST 9: TILTED PODIUM COORDINATES

function checkTiltedPodium( ...
    surfacePoint, obst, projectileRadius)

    % Rotate the podium by 30 degrees around the world y-axis.

    angle = deg2rad(30);

    ex = [cos(angle); 0; -sin(angle)];
    ey = [0; 1; 0];
    n = [sin(angle); 0; cos(angle)];

    podiumBasis = [ex, ey, n];

    surfacePoint = [3; -2; 4];

    % Define the trajectory in podium-local coordinates.

    localStart = [-2; 0; 0.5];
    localEnd = [2; 0; 0.5];

    % Transform positions and velocities into world coordinates.

    worldStart = surfacePoint + podiumBasis * localStart;
    worldEnd = surfacePoint + podiumBasis * localEnd;

    [t, states] = makeLinearTrajectory(worldStart, worldEnd);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'Collision was not detected on the tilted podium.');

    assert(abs(collision.time - 0.35) < 1e-8, ...
        'Tilted-podium collision time is incorrect.');

    expectedWorldPosition = surfacePoint + ...
        podiumBasis * [-0.6; 0; 0.5];

    assertVectorClose( ...
        collision.position, expectedWorldPosition, 1e-8, ...
        'Tilted-podium impact position is incorrect.');

    expectedNormal = podiumBasis * [-1; 0; 0];

    assertVectorClose( ...
        collision.normal, expectedNormal, 1e-8, ...
        'Tilted-podium collision normal is incorrect.');

end


%% TEST 10: INITIAL OVERLAP

function checkInitialOverlap( ...
    surfacePoint, podiumBasis, obst, projectileRadius)

    % Projectile starts inside the cylinder.

    [t, states] = makeLinearTrajectory( ...
        [0; 0; 0.5], [0; 0; 0.5]);

    collision = findProjectileObstacleCollision( ...
        t, states, surfacePoint, podiumBasis, obst, ...
        projectileRadius);

    assert(collision.found, ...
        'Initial obstacle overlap was not identified.');

    assert(collision.initialOverlap, ...
        'Initial overlap flag was not set.');

    assert(abs(collision.time) < 1e-12, ...
        'Initial overlap should be reported at time zero.');

    assert(collision.clearance < 0, ...
        'Initial overlap should have negative clearance.');

end


%% SHARED HELPER: LINEAR TRAJECTORY

function [t, states] = makeLinearTrajectory(p0, p1)
%MAKELINEARTRAJECTORY Construct a one-second constant-velocity trajectory.
%
% Cubic Hermite interpolation reproduces this linear trajectory exactly.

    p0 = p0(:);
    p1 = p1(:);

    velocity = p1 - p0;

    t = [0; 1];

    states = [
        p0.', velocity.'
        p1.', velocity.'
    ];

end


%% SHARED HELPER: VECTOR COMPARISON

function assertVectorClose(actual, expected, tolerance, message)

    errorMagnitude = norm(actual(:) - expected(:), inf);

    assert(errorMagnitude <= tolerance, ...
        '%s Maximum component error: %.6e', ...
        message, errorMagnitude);

end


%% SHARED HELPER: TEST EXECUTION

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