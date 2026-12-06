function report = verifyResolvePuckObstacleCollisions()
%VERIFYRESOLVEPUCKOBSTACLECOLLISIONS
% Verification suite for resolvePuckObstacleCollisions.
%
% Tests:
%   1. Free flight with no obstacles.
%   2. Free flight with a distant obstacle.
%   3. Head-on collision with complete pass-through of obstacle region.
%   4. Grazing collision and tangential velocity conservation.
%   5. Collision under constant acceleration.
%   6. Puck separating from an obstacle is not falsely reflected.
%   7. Collision diagnostics are consistent.
%   8. Initial overlap is rejected.
%
% Run using:
%   report = verifyResolvePuckObstacleCollisions();
%
% Required functions:
%   resolvePuckObstacleCollisions
%
% Obstacle format:
%   [u_center, v_center, radius, height]
%
% All tests use podium-local two-dimensional coordinates.


    %% Configure project paths

    stage5_dir = fileparts(mfilename('fullpath'));
    src_dir = fileparts(stage5_dir);
    project_root = fileparts(src_dir);

    if ~isfolder(src_dir)
        error('Could not locate the project src directory.');
    end

    addpath(genpath(src_dir));

    rehash toolboxcache;


    %% Test definitions

    testNames = {
        'free_flight_without_obstacles'
        'free_flight_with_distant_obstacle'
        'head_on_collision_and_pass_through'
        'grazing_collision'
        'collision_under_acceleration'
        'separating_puck_not_reflected'
        'collision_diagnostics'
        'initial_overlap_rejected'
    };

    testFunctions = {
        @checkFreeFlight
        @checkDistantObstacle
        @checkHeadOnCollision
        @checkGrazingCollision
        @checkAcceleratedCollision
        @checkSeparatingPuck
        @checkCollisionDiagnostics
        @checkInitialOverlap
    };

    %% Run tests

    nTests = numel(testFunctions);

    passed = false(nTests, 1);
    details = cell(nTests, 1);

    fprintf('\nPuck-obstacle collision verification\n');
    fprintf('------------------------------------\n');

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

        fprintf('All puck-obstacle collision checks passed.\n');

    else

        warning('verifyResolvePuckObstacleCollisions:Failures', ...
            '%d of %d verification tests failed.', ...
            nTests - nPassed, nTests);

    end

end


%% TEST 1: FREE FLIGHT WITHOUT OBSTACLES

function checkFreeFlight()
% Check ordinary constant-acceleration motion.

    pos = [1; 2];
    vel = [3; -1];
    acceleration = [0.5; -2];

    obst = zeros(0, 4);

    puckR = 0.1;
    dt = 0.4;

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    posExpected = pos + vel*dt ...
        + 0.5*acceleration*dt^2;

    velExpected = vel + acceleration*dt;

    assertVectorClose( ...
        posActual, posExpected, 1e-12, ...
        'Free-flight position is incorrect.');

    assertVectorClose( ...
        velActual, velExpected, 1e-12, ...
        'Free-flight velocity is incorrect.');

    assert(info.count == 0, ...
        'Unexpected collision was reported.');

end


%% TEST 2: FREE FLIGHT WITH A DISTANT OBSTACLE

function checkDistantObstacle()
% Verify that an obstacle which is never approached does not interfere
% with ordinary puck motion.

    pos = [2; 2];
    vel = [1; -0.5];
    acceleration = [0.2; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.3;

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    posExpected = pos + vel*dt ...
        + 0.5*acceleration*dt^2;

    velExpected = vel + acceleration*dt;

    assertVectorClose( ...
        posActual, posExpected, 1e-12, ...
        'Distant obstacle incorrectly changed position.');

    assertVectorClose( ...
        velActual, velExpected, 1e-12, ...
        'Distant obstacle incorrectly changed velocity.');

    assert(info.count == 0, ...
        'Collision was reported with a distant obstacle.');

end


%% TEST 3: HEAD-ON COLLISION AND COMPLETE PASS-THROUGH

function checkHeadOnCollision()
% The puck travels completely through the obstacle region during the
% timestep if collision detection is not performed continuously.
%
% Obstacle effective radius = 0.5 + 0.1 = 0.6 m.
%
% Initial position = [-1; 0]
% Initial velocity = [2; 0]
%
% Contact occurs at x = -0.6 after 0.2 seconds.
% Velocity then reverses.
%
% Remaining time = 1.0 second.
% Expected final position = [-2.6; 0].

    pos = [-1; 0];
    vel = [2; 0];
    acceleration = [0; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 1.2;

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    posExpected = [-2.6; 0];
    velExpected = [-2; 0];

    assert(info.count == 1, ...
        'Expected exactly one obstacle collision.');

    assert(abs(info.times(1) - 0.2) < 1e-10, ...
        'Head-on collision time is incorrect.');

    assertVectorClose( ...
        info.positions(1, :).', [-0.6; 0], 1e-10, ...
        'Collision position is incorrect.');

    assertVectorClose( ...
        posActual, posExpected, 1e-10, ...
        'Final position after reflection is incorrect.');

    assertVectorClose( ...
        velActual, velExpected, 1e-10, ...
        'Head-on reflection velocity is incorrect.');

end


%% TEST 4: GRAZING COLLISION

function checkGrazingCollision()
% Verify an off-centre collision.
%
% The incoming velocity has both normal and tangential components
% relative to the collision surface.
%
% The normal component must reverse.
% The tangential component must remain unchanged.
% Speed must be conserved.

    effectiveRadius = 0.6;

    pos = [-1; 0.59];
    vel = [2; 0];
    acceleration = [0; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.6;

    % Analytical collision position.
    collisionX = -sqrt(effectiveRadius^2 - pos(2)^2);

    collisionPosition = [collisionX; pos(2)];

    % Analytical collision time.
    collisionTime = ...
        (collisionX - pos(1)) / vel(1);

    normal = collisionPosition / effectiveRadius;

    % Expected elastic reflection.
    velExpectedAfter = vel ...
        - 2*dot(vel, normal)*normal;

    remainingTime = dt - collisionTime;

    posExpected = collisionPosition ...
        + velExpectedAfter*remainingTime;

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    %% Verify collision

    assert(info.count == 1, ...
        'Expected one grazing collision.');

    assert(abs(info.times(1) - collisionTime) < 1e-9, ...
        'Grazing collision time is incorrect.');

    %% Verify collision geometry

    assertVectorClose( ...
        info.normals(1, :).', normal, 1e-9, ...
        'Collision normal is incorrect.');

    %% Verify normal velocity reversal

    normalVelocityBefore = dot(vel, normal);
    normalVelocityAfter = dot(velActual, normal);

    assert(abs(normalVelocityAfter + normalVelocityBefore) < 1e-9, ...
        'Normal velocity was not correctly reversed.');

    %% Verify tangential velocity conservation

    tangent = [-normal(2); normal(1)];

    tangentBefore = dot(vel, tangent);
    tangentAfter = dot(velActual, tangent);

    assert(abs(tangentAfter - tangentBefore) < 1e-9, ...
        'Tangential velocity was not conserved.');

    %% Verify speed conservation

    assert(abs(norm(velActual) - norm(vel)) < 1e-9, ...
        'Kinetic energy was not conserved.');

    %% Verify final state

    assertVectorClose( ...
        posActual, posExpected, 1e-9, ...
        'Grazing collision final position is incorrect.');

    assertVectorClose( ...
        velActual, velExpectedAfter, 1e-9, ...
        'Grazing collision final velocity is incorrect.');

end


%% TEST 5: COLLISION UNDER CONSTANT ACCELERATION

function checkAcceleratedCollision()
% Verify that acceleration is accounted for both before and after
% a collision.
%
% The puck starts at x = -1 with velocity +2 and acceleration -1.
%
% It reaches the obstacle boundary at x = -0.6.
% Collision time is:
%
%   t = 2 - sqrt(3.2)
%
% After the collision, velocity reverses.
% Acceleration continues in the outward direction.

    pos = [-1; 0];
    vel = [2; 0];
    acceleration = [-1; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.5;

    %% Analytical collision solution

    effectiveRadius = 0.6;

    collisionTime = 2 - sqrt(3.2);

    velocityBefore = 2 - collisionTime;

    velocityAfter = -velocityBefore;

    remainingTime = dt - collisionTime;

    posExpected = [ ...
        -effectiveRadius ...
            + velocityAfter*remainingTime ...
            + 0.5*acceleration(1)*remainingTime^2; ...
        0];

    velExpected = [ ...
        velocityAfter + acceleration(1)*remainingTime; ...
        0];

    %% Run collision resolver

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    %% Verify collision

    assert(info.count == 1, ...
        'Expected exactly one collision.');

    assert(abs(info.times(1) - collisionTime) < 1e-9, ...
        'Accelerated collision time is incorrect.');

    assert(abs(info.velocitiesBefore(1, 1) - velocityBefore) < 1e-9, ...
        'Pre-collision velocity is incorrect.');

    %% Verify final state

    assertVectorClose( ...
        posActual, posExpected, 1e-9, ...
        'Accelerated final position is incorrect.');

    assertVectorClose( ...
        velActual, velExpected, 1e-9, ...
        'Accelerated final velocity is incorrect.');

end


%% TEST 6: SEPARATING PUCK IS NOT REFLECTED

function checkSeparatingPuck()
% Start exactly at the obstacle boundary, but moving away.
% The velocity must not be reflected again.

    pos = [-0.6; 0];
    vel = [-1; 0];
    acceleration = [0; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.1;

    [posActual, velActual, info] = ...
        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    posExpected = [-0.7; 0];
    velExpected = [-1; 0];

    assert(info.count == 0, ...
        'A separating puck was incorrectly classified as colliding.');

    assertVectorClose( ...
        posActual, posExpected, 1e-12, ...
        'Separating puck position is incorrect.');

    assertVectorClose( ...
        velActual, velExpected, 1e-12, ...
        'Separating puck velocity was incorrectly changed.');

end


%% TEST 7: COLLISION DIAGNOSTICS

function checkCollisionDiagnostics()
% Verify that the collision information is internally consistent.

    pos = [-1; 0];
    vel = [2; 0];
    acceleration = [0; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.3;

    [~, ~, info] = resolvePuckObstacleCollisions( ...
        pos, vel, acceleration, obst, puckR, dt);

    assert(info.count == 1, ...
        'Expected one collision.');

    assert(info.obstacleIndices(1) == 1, ...
        'Incorrect obstacle index recorded.');

    assert(abs(norm(info.normals(1, :)) - 1) < 1e-10, ...
        'Recorded collision normal is not a unit vector.');

    assert(size(info.positions, 1) == info.count, ...
        'Collision position count is inconsistent.');

    assert(size(info.velocitiesBefore, 1) == info.count, ...
        'Pre-collision velocity count is inconsistent.');

    assert(size(info.velocitiesAfter, 1) == info.count, ...
        'Post-collision velocity count is inconsistent.');

    assert(info.times(1) >= 0 && info.times(1) <= dt, ...
        'Recorded collision time is outside the timestep.');

    assertVectorClose( ...
        info.velocitiesBefore(1, :).', [2; 0], 1e-10, ...
        'Incorrect recorded incoming velocity.');

    assertVectorClose( ...
        info.velocitiesAfter(1, :).', [-2; 0], 1e-10, ...
        'Incorrect recorded outgoing velocity.');

end


%% TEST 8: INITIAL OVERLAP IS REJECTED

function checkInitialOverlap()
% The resolver should not silently accept a puck that starts significantly
% inside an obstacle.

    pos = [-0.5; 0];
    vel = [1; 0];
    acceleration = [0; 0];

    obst = [0, 0, 0.5, 1.0];

    puckR = 0.1;
    dt = 0.1;

    caughtExpectedError = false;

    try

        resolvePuckObstacleCollisions( ...
            pos, vel, acceleration, obst, puckR, dt);

    catch ME

        caughtExpectedError = contains( ...
            ME.message, 'Initial puck position overlaps obstacle');

    end

    assert(caughtExpectedError, ...
        'Initial overlap was not rejected with the expected error.');

end


%% SHARED ASSERTION HELPERS

function assertVectorClose(actual, expected, tolerance, message)

    errorMagnitude = norm(actual(:) - expected(:), inf);

    assert(errorMagnitude <= tolerance, ...
        '%s Maximum component error: %.6e', ...
        message, errorMagnitude);

end


function [passed, detail] = runCheck(checkFunction)
% Execute one test without terminating the entire suite.

    try

        checkFunction();

        passed = true;
        detail = 'Passed';

    catch ME

        passed = false;
        detail = ME.message;

    end

end