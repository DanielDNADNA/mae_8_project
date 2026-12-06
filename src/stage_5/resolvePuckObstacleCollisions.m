function [pos_new, vel_new, collisionInfo] = ...
    resolvePuckObstacleCollisions( ...
        pos, vel, acceleration, obst, puckR, dt)
%RESOLVEPUCKOBSTACLECOLLISIONS Resolve puck collisions with fixed obstacles.
%
% Inputs:
%   pos          - Initial puck position [u; v] (2-element vector)
%   vel          - Initial puck velocity [du/dt; dv/dt]
%   acceleration - Constant puck acceleration during this timestep (2-vector)
%   obst         - N-by-4 obstacle matrix:
%                  [u_center, v_center, radius, height]
%   puckR        - Puck radius
%   dt           - Duration of the timestep
%
% Outputs:
%   pos_new      - Final puck position after resolving collisions
%   vel_new      - Final puck velocity after resolving collisions
%   collisionInfo - Collision diagnostics:
%       count             - Number of collisions
%       times             - Collision times relative to timestep start
%       obstacleIndices   - Indices of collided obstacles
%       positions         - Collision positions (N-by-2)
%       normals           - Collision normals (N-by-2)
%       velocitiesBefore  - Velocities immediately before collision
%       velocitiesAfter   - Velocities immediately after collision
%
% Physical model:
%   - Puck and obstacles are circular in the podium plane.
%   - Obstacles are stationary.
%   - Collisions are perfectly elastic and frictionless.
%   - Acceleration is constant between collision events.
%   - The remaining timestep is integrated after each collision.
%
% Collision detection:
%   Uses the continuous puck trajectory within the timestep rather than
%   checking only the proposed endpoint.
%
% Notes:
%   - Obstacles are specified in podium-local coordinates.
%   - Obstacle height is not used for puck collisions.
%   - Simultaneous collisions with multiple obstacles are not resolved
%     as a coupled multi-contact problem.
%   - Persistent contact under acceleration is approximated by removing
%     acceleration directed into an obstacle while contact is maintained.

    %% Validate inputs

    validateattributes(pos, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    validateattributes(vel, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    validateattributes(acceleration, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    validateattributes(puckR, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(dt, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if isempty(obst)
        obst = zeros(0, 4);
    else
        validateattributes(obst, {'numeric'}, ...
            {'real', 'finite', '2d', 'ncols', 4});

        if any(obst(:,3) <= 0)
            error('All obstacle radii must be positive.');
        end

        if any(obst(:,4) <= 0)
            error('All obstacle heights must be positive.');
        end
    end

    %% Normalize vector dimensions

    pos = pos(:);
    vel = vel(:);
    acceleration = acceleration(:);

    %% Initialize collision diagnostics

    collisionInfo = struct();

    collisionInfo.count = 0;

    collisionInfo.times = zeros(0, 1);
    collisionInfo.obstacleIndices = zeros(0, 1);

    collisionInfo.positions = zeros(0, 2);
    collisionInfo.normals = zeros(0, 2);

    collisionInfo.velocitiesBefore = zeros(0, 2);
    collisionInfo.velocitiesAfter = zeros(0, 2);

    %% Configure numerical tolerances

    timeTolerance = 100 * eps(max(1, dt));

    maxCollisionsPerStep = 20;

    remainingTime = dt;
    elapsedTime = 0;

    %% Check initial position

    % The puck must not begin significantly inside an obstacle.
    % Small floating-point penetration is corrected by projection.

    for j = 1:size(obst, 1)

        center = obst(j, 1:2).';

        effectiveRadius = obst(j, 3) + puckR;

        displacement = pos - center;
        distance = norm(displacement);

        positionScale = max([ ...
            1, distance, effectiveRadius, norm(center), norm(pos)]);

        positionTolerance = 100 * eps(positionScale);

        if distance < effectiveRadius - positionTolerance

            error(['Initial puck position overlaps obstacle %d. ' ...
                   'Check the initial conditions.'], j);

        elseif distance < effectiveRadius

            if distance == 0
                error(['Puck centre coincides with obstacle %d centre. ' ...
                       'Collision normal is undefined.'], j);
            end

            pos = center + effectiveRadius * ...
                displacement / distance;

        end

    end

    %% Process collisions until the timestep is exhausted

    while remainingTime > timeTolerance

        if collisionInfo.count >= maxCollisionsPerStep

            error(['Exceeded maximum obstacle collisions per timestep. ' ...
                   'Check obstacle geometry and timestep size.']);

        end

        %% Account for sustained contact under acceleration

        % If a puck is touching an obstacle, is not moving into it,
        % and acceleration points inward, remove that inward component.
        %
        % This approximates the normal contact force while the puck
        % remains against the obstacle.

        accelerationStep = acceleration;

        velocityTolerance = 1e-12 * max(1, norm(vel));

        for j = 1:size(obst, 1)

            center = obst(j, 1:2).';

            effectiveRadius = obst(j, 3) + puckR;

            displacement = pos - center;
            distance = norm(displacement);

            if distance == 0
                error('Undefined collision normal for obstacle %d.', j);
            end

            normal = displacement / distance;

            positionScale = max([ ...
                1, distance, effectiveRadius, norm(center), norm(pos)]);

            positionTolerance = 100 * eps(positionScale);

            if abs(distance - effectiveRadius) <= positionTolerance

                normalVelocity = dot(vel, normal);

                if normalVelocity >= -velocityTolerance

                    normalAcceleration = ...
                        dot(accelerationStep, normal);

                    if normalAcceleration < 0

                        accelerationStep = accelerationStep ...
                            - normalAcceleration * normal;

                    end

                end

            end

        end

        %% Find earliest collision with any obstacle

        earliestTime = Inf;
        earliestObstacle = NaN;

        for j = 1:size(obst, 1)

            center = obst(j, 1:2).';

            effectiveRadius = obst(j, 3) + puckR;

            collisionFraction = findFirstCircleEntry( ...
                pos, vel, accelerationStep, ...
                center, effectiveRadius, remainingTime);

            if ~isnan(collisionFraction)

                candidateTime = collisionFraction * remainingTime;

                if candidateTime < earliestTime

                    earliestTime = candidateTime;
                    earliestObstacle = j;

                end

            end

        end

        %% No collision: complete remaining free-flight motion

        if isnan(earliestObstacle)

            pos_new = pos + vel * remainingTime ...
                + 0.5 * accelerationStep * remainingTime^2;

            vel_new = vel + accelerationStep * remainingTime;

            elapsedTime = elapsedTime + remainingTime;
            remainingTime = 0;

            pos = pos_new;
            vel = vel_new;

            break;

        end

        %% Calculate state immediately before collision

        collisionTime = earliestTime;

        collisionObstacle = earliestObstacle;

        collisionPosition = pos + vel * collisionTime ...
            + 0.5 * accelerationStep * collisionTime^2;

        collisionVelocity = vel + accelerationStep * collisionTime;

        center = obst(collisionObstacle, 1:2).';

        normal = collisionPosition - center;

        normalMagnitude = norm(normal);

        if normalMagnitude == 0
            error('Collision normal is undefined.');
        end

        normal = normal / normalMagnitude;

        %% Reflect velocity

        % Perfectly elastic collision against a stationary,
        % frictionless circular obstacle.

        reflectedVelocity = collisionVelocity ...
            - 2 * dot(collisionVelocity, normal) * normal;

        %% Record collision information

        collisionInfo.count = collisionInfo.count + 1;

        collisionInfo.times(end+1, 1) = ...
            elapsedTime + collisionTime;

        collisionInfo.obstacleIndices(end+1, 1) = ...
            collisionObstacle;

        collisionInfo.positions(end+1, :) = ...
            collisionPosition.';

        collisionInfo.normals(end+1, :) = ...
            normal.';

        collisionInfo.velocitiesBefore(end+1, :) = ...
            collisionVelocity.';

        collisionInfo.velocitiesAfter(end+1, :) = ...
            reflectedVelocity.';

        %% Advance to collision state

        pos = collisionPosition;
        vel = reflectedVelocity;

        elapsedTime = elapsedTime + collisionTime;

        remainingTime = remainingTime - collisionTime;

        % Protect against tiny negative values caused by roundoff.
        remainingTime = max(0, remainingTime);

    end

    %% Finish any negligible remaining interval

    if remainingTime > 0

        pos = pos + vel * remainingTime ...
            + 0.5 * acceleration * remainingTime^2;

        vel = vel + acceleration * remainingTime;

    end

    %% Return final state

    pos_new = pos;
    vel_new = vel;

end


function collisionFraction = findFirstCircleEntry( ...
    pos, vel, acceleration, center, radius, remainingTime)
%FINDFIRSTCIRCLEENTRY Find first entry into an expanded circular obstacle.
%
% Returns the normalized collision time s in [0,1].
%
% Position is represented by:
%
%   p(s) = p0 + q1*s + q2*s^2
%
% The circle-contact equation is a polynomial of degree at most four.
% Real roots are examined, and only inward crossings are accepted.

    collisionFraction = NaN;

    %% Construct normalized trajectory

    q0 = pos - center;

    q1 = vel * remainingTime;

    q2 = 0.5 * acceleration * remainingTime^2;

    %% Construct circle-intersection polynomial

    coefficients = [ ...
        dot(q2, q2), ...
        2 * dot(q1, q2), ...
        dot(q1, q1) + 2 * dot(q0, q2), ...
        2 * dot(q0, q1), ...
        dot(q0, q0) - radius^2];

    %% Remove leading zero coefficients

    firstNonzero = find(coefficients ~= 0, 1, 'first');

    if isempty(firstNonzero)
        return;
    end

    coefficients = coefficients(firstNonzero:end);

    %% Calculate polynomial roots

    candidateRoots = roots(coefficients);

    if isempty(candidateRoots)
        return;
    end

    %% Sort candidate roots by time

    realRoots = [];

    for k = 1:numel(candidateRoots)

        rootValue = candidateRoots(k);

        imaginaryTolerance = ...
            1e-8 * max(1, abs(real(rootValue)));

        if abs(imag(rootValue)) <= imaginaryTolerance

            realRoots(end+1) = real(rootValue); %#ok<AGROW>

        end

    end

    realRoots = sort(realRoots);

    %% Find earliest inward crossing

    for k = 1:numel(realRoots)

        s = realRoots(k);

        rootTolerance = 1e-10;

        if s < -rootTolerance || s > 1 + rootTolerance
            continue;
        end

        % Clamp roots that are numerically just outside the interval.
        s = min(max(s, 0), 1);

        relativePosition = q0 + q1*s + q2*s^2;

        relativeDerivative = q1 + 2*q2*s;

        % Negative radial derivative means the puck is entering
        % the expanded obstacle region.
        radialDerivative = dot( ...
            relativePosition, relativeDerivative);

        derivativeTolerance = 1e-12 * max( ...
            1, norm(relativePosition) * norm(relativeDerivative));

        if radialDerivative < -derivativeTolerance

            collisionFraction = s;
            return;

        end

    end

end