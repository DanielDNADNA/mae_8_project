
function [S, diagnostics] = simulateMultiplePucks( ...
    arenaRadius, puckRadius, initialPositions, initialVelocities, ...
    endTime, timeStep, obstacles)
%SIMULATEMULTIPLEPUCKS Simulate interacting pucks in a circular arena.
%
% Inputs:
%   arenaRadius       - Arena radius [m]
%   puckRadius        - Common puck radius [m]
%   initialPositions  - N-by-2 initial positions [u,v]
%   initialVelocities - N-by-2 initial velocities [du/dt,dv/dt]
%   endTime           - Simulation end time [s]
%   timeStep          - Fixed integration timestep [s]
%   obstacles         - Optional Nobs-by-4 obstacle matrix
%                       [u_center,v_center,radius,height]
%
% Output:
%   S.t               - Shared time vector
%   S.X, S.Y          - Puck positions (time steps x pucks)
%   S.VX, S.VY        - Puck velocities (time steps x pucks)
%
% Uses:
%   resolvePuckPairCollisions
%   resolvePuckObstacleCollisions
%
% Modeling:
%   - Constant velocity between collision events.
%   - Elastic puck-puck collisions.
%   - Elastic puck-obstacle collisions.
%   - Circular arena boundary.
%   - Discrete-time pair collision detection.
%
% The integration assumes a flat podium with no in-plane acceleration.

    %% 1. Validate inputs

    validateattributes(arenaRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(puckRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive', '<', arenaRadius});

    validateattributes(initialPositions, {'numeric'}, ...
        {'real', 'finite', '2d', 'ncols', 2, 'nonempty'});

    validateattributes(initialVelocities, {'numeric'}, ...
        {'real', 'finite', '2d', 'ncols', 2});

    validateattributes(endTime, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(timeStep, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if ~isequal(size(initialPositions), size(initialVelocities))
        error('Initial positions and velocities must have identical sizes.');
    end

    if nargin < 7 || isempty(obstacles)
        obstacles = zeros(0,4);
    else
        validateattributes(obstacles, {'numeric'}, ...
            {'real', 'finite', '2d', 'ncols', 4});

        if any(obstacles(:,3) <= 0) || any(obstacles(:,4) <= 0)
            error('Obstacle radii and heights must be positive.');
        end
    end

    %% 2. Initialize state

    positions = initialPositions;
    velocities = initialVelocities;

    numPucks = size(positions,1);

    effectiveArenaRadius = arenaRadius - puckRadius;
    puckDiameter = 2*puckRadius;

    positionTolerance = 1e-9;

    if any(vecnorm(positions,2,2) > ...
            effectiveArenaRadius + positionTolerance)

        error('One or more initial pucks are outside the arena.');

    end

    % Initial puck-puck overlap check.
    dx = positions(:,1) - positions(:,1).';
    dy = positions(:,2) - positions(:,2).';

    initialPairDistances = hypot(dx,dy);

    overlapMask = triu( ...
        initialPairDistances < puckDiameter-positionTolerance, 1);

    if any(overlapMask(:))
        error('Initial puck positions contain overlapping pairs.');
    end

    % Initial puck-obstacle overlap check.
    for j = 1:size(obstacles,1)

        obstacleCenter = obstacles(j,1:2);

        obstacleDistance = vecnorm( ...
            positions-obstacleCenter,2,2);

        expandedRadius = obstacles(j,3)+puckRadius;

        if any(obstacleDistance < expandedRadius-positionTolerance)
            error('An initial puck overlaps obstacle %d.',j);
        end

    end

    %% 3. Construct shared time vector

    numSteps = ceil(endTime/timeStep);

    time = (0:numSteps)'*timeStep;

    % Ensure that the final time is exactly the requested endpoint.
    time(end) = endTime;

    %% 4. Preallocate synchronized histories

    X = zeros(numSteps+1,numPucks);
    Y = zeros(numSteps+1,numPucks);

    VX = zeros(numSteps+1,numPucks);
    VY = zeros(numSteps+1,numPucks);

    X(1,:) = positions(:,1).';
    Y(1,:) = positions(:,2).';

    VX(1,:) = velocities(:,1).';
    VY(1,:) = velocities(:,2).';

    %% 5. Initialize diagnostics

    diagnostics = struct();

    diagnostics.numPucks = numPucks;
    diagnostics.numSteps = numSteps;
    diagnostics.timeStep = timeStep;
    diagnostics.endTime = endTime;

    diagnostics.pairCollisionImpulseCount = 0;
    diagnostics.obstacleCollisionCount = 0;
    diagnostics.wallCollisionCount = 0;

    diagnostics.obstacleProjectionCorrections = 0;

    %% 6. Advance all pucks together

    for k = 1:numSteps

        h = time(k+1)-time(k);

        nextPositions = zeros(numPucks,2);
        nextVelocities = zeros(numPucks,2);

        %% 6A. Advance individual pucks and resolve obstacles

        for i = 1:numPucks

            p = positions(i,:).';
            v = velocities(i,:).';

            % Broad-phase obstacle check.
            % The puck cannot reach an obstacle farther away than
            % its current expanded radius plus speed times timestep.

            checkObstacles = false;

            if ~isempty(obstacles)

                distances = vecnorm( ...
                    obstacles(:,1:2)-p.',2,2);

                expandedRadii = obstacles(:,3)+puckRadius;

                checkObstacles = any( ...
                    distances <= expandedRadii+norm(v)*h);

            end

            if checkObstacles

                [pNew,vNew,collisionInfo] = ...
                    resolvePuckObstacleCollisions( ...
                        p,v,[0;0],obstacles,puckRadius,h);

                diagnostics.obstacleCollisionCount = ...
                    diagnostics.obstacleCollisionCount + ...
                    collisionInfo.count;

            else

                % Free flight.
                pNew = p+v*h;
                vNew = v;

            end

            % Enforce circular arena boundary.
            [pNew,vNew,wallHit] = ...
                enforceCircularWall( ...
                    pNew,vNew,effectiveArenaRadius);

            diagnostics.wallCollisionCount = ...
                diagnostics.wallCollisionCount + wallHit;

            nextPositions(i,:) = pNew.';
            nextVelocities(i,:) = vNew.';

        end

        %% 6B. Resolve puck-puck collisions

        [nextPositions,nextVelocities,pairCount] = ...
            resolvePuckPairCollisions( ...
                nextPositions,nextVelocities,puckRadius);

        diagnostics.pairCollisionImpulseCount = ...
            diagnostics.pairCollisionImpulseCount+pairCount;

        %% 6C. Re-enforce geometric constraints after pair resolution

        % Pairwise positional correction can move a puck slightly
        % outside the arena or into a fixed obstacle.
        %
        % Two correction passes reduce these secondary overlaps.

        for pass = 1:2

            for i = 1:numPucks

                p = nextPositions(i,:).';
                v = nextVelocities(i,:).';

                [p,v,wallHit] = enforceCircularWall( ...
                    p,v,effectiveArenaRadius);

                diagnostics.wallCollisionCount = ...
                    diagnostics.wallCollisionCount+wallHit;

                if ~isempty(obstacles)

                    [p,v,nCorrections] = projectOutsideObstacles( ...
                        p,v,obstacles,puckRadius);

                    diagnostics.obstacleProjectionCorrections = ...
                        diagnostics.obstacleProjectionCorrections+ ...
                        nCorrections;

                end

                nextPositions(i,:) = p.';
                nextVelocities(i,:) = v.';

            end

        end

        %% 6D. Store synchronized state

        positions = nextPositions;
        velocities = nextVelocities;

        X(k+1,:) = positions(:,1).';
        Y(k+1,:) = positions(:,2).';

        VX(k+1,:) = velocities(:,1).';
        VY(k+1,:) = velocities(:,2).';

    end

    %% 7. Return histories in scenarioCStateAtTime format

    S = struct();

    S.t = time;

    S.X = X;
    S.Y = Y;

    S.VX = VX;
    S.VY = VY;

end


%% Local helper: circular arena boundary

function [p,v,collided] = enforceCircularWall(p,v,radius)

    p = p(:);
    v = v(:);

    collided = 0;

    distance = norm(p);

    if distance == 0
        return;
    end

    normal = p/distance;

    tolerance = 1e-10*max(1,radius);

    if distance > radius

        % Project the puck centre back onto the effective boundary.
        p = radius*normal;

        % Reflect only if the puck is travelling outward.
        normalVelocity = dot(v,normal);

        if normalVelocity > 0
            v = v-2*normalVelocity*normal;
        end

        collided = 1;

    elseif radius-distance <= tolerance

        normalVelocity = dot(v,normal);

        if normalVelocity > 0

            p = radius*normal;
            v = v-2*normalVelocity*normal;

            collided = 1;

        end

    end

end


%% Local helper: correct obstacle penetration following pair collisions

function [p,v,nCorrections] = projectOutsideObstacles( ...
    p,v,obstacles,puckRadius)

    nCorrections = 0;

    for j = 1:size(obstacles,1)

        center = obstacles(j,1:2).';

        expandedRadius = obstacles(j,3)+puckRadius;

        displacement = p-center;
        distance = norm(displacement);

        if distance < expandedRadius

            if distance < 1e-12

                % Deterministic fallback when the normal is undefined.
                normal = [1;0];

            else

                normal = displacement/distance;

            end

            p = center+expandedRadius*normal;

            normalVelocity = dot(v,normal);

            if normalVelocity < 0
                v = v-2*normalVelocity*normal;
            end

            nCorrections = nCorrections+1;

        end

    end

end
