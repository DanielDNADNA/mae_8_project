function collision = findProjectileObstacleCollision( ...
    t, states, surfacePoint, podiumBasis, obst, projectileRadius)
%FINDPROJECTILEOBSTACLECOLLISION
% Find the first collision between a projectile sphere and fixed cylinders.
%
% Inputs:
%   t               - N-element projectile trajectory time vector
%   states          - N-by-6 trajectory state matrix:
%                     [x, y, z, vx, vy, vz]
%   surfacePoint    - 3-element point on the podium base plane
%   podiumBasis     - 3-by-3 orthonormal matrix:
%                     [ex, ey, n]
%                     Columns are the podium-local basis vectors
%   obst            - N-by-4 obstacle matrix:
%                     [u_center, v_center, radius, height]
%   projectileRadius - Projectile sphere radius
%
% Output:
%   collision       - Struct containing:
%       found           - Whether a collision was detected
%       time            - Collision time relative to trajectory start
%       position        - Projectile centre at collision (world coordinates)
%       velocity        - Projectile velocity at collision (world coordinates)
%       obstacleIndex   - Index of the collided obstacle
%       obstaclePoint   - Closest point on the cylinder (world coordinates)
%       normal          - Collision normal (world coordinates)
%       localPosition   - Projectile centre in podium-local coordinates
%       clearance       - Distance to cylinder minus projectile radius
%       segmentIndex    - Trajectory interval containing collision
%       fraction        - Normalized time within that interval
%       initialOverlap  - Whether the projectile starts inside an obstacle
%
% Geometry:
%   Each obstacle is a stationary finite cylinder resting on the podium.
%   Its axis is parallel to the podium normal.
%
% Collision model:
%   The projectile is treated as a sphere. Collision occurs when the
%   distance from its centre to the solid cylinder is <= projectileRadius.
%
% Numerical method:
%   - Cubic Hermite interpolation between trajectory samples.
%   - Search within each interval using internal subdivisions.
%   - Minimize the separation function within each subdivision.
%   - Refine crossing times using fzero.
%
% Notes:
%   - This function does not modify projectile dynamics after collision.
%   - It searches the entire supplied trajectory. The caller should
%     compare collision.time against podium impact time.
%   - Simultaneous collisions with multiple obstacles are not treated
%     as a coupled contact problem.


    %% Validate inputs

    validateattributes(t, {'numeric'}, ...
        {'real', 'finite', 'vector', 'nonempty'});

    validateattributes(states, {'numeric'}, ...
        {'real', 'finite', '2d', 'ncols', 6});

    validateattributes(surfacePoint, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(podiumBasis, {'numeric'}, ...
        {'real', 'finite', 'size', [3, 3]});

    validateattributes(projectileRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if size(states, 1) ~= numel(t)
        error('t and states must contain the same number of samples.');
    end

    if numel(t) < 2
        error('At least two trajectory samples are required.');
    end

    t = t(:);
    surfacePoint = surfacePoint(:);

    if any(diff(t) <= 0)
        error('Trajectory times must be strictly increasing.');
    end

    %% Validate podium basis

    orthogonalityError = norm( ...
        podiumBasis' * podiumBasis - eye(3), 'fro');

    %% Validate obstacle geometry

    if isempty(obst)

        obst = zeros(0, 4);

    else

        validateattributes(obst, {'numeric'}, ...
            {'real', 'finite', '2d', 'ncols', 4});

        if any(obst(:, 3) <= 0)
            error('All obstacle radii must be positive.');
        end

        if any(obst(:, 4) <= 0)
            error('All obstacle heights must be positive.');
        end

    end

    %% Initialize output

    collision = struct();

    collision.found = false;

    collision.time = NaN;
    collision.position = NaN(3, 1);
    collision.velocity = NaN(3, 1);

    collision.obstacleIndex = NaN;

    collision.obstaclePoint = NaN(3, 1);
    collision.normal = NaN(3, 1);

    collision.localPosition = NaN(3, 1);

    collision.clearance = NaN;

    collision.segmentIndex = NaN;
    collision.fraction = NaN;

    collision.initialOverlap = false;

    if isempty(obst)
        return;
    end

    %% Configure numerical search

    subdivisionsPerInterval = 32;

    fzeroOptions = optimset( ...
        'Display', 'off', ...
        'TolX', 1e-12);

    fminOptions = optimset( ...
        'Display', 'off', ...
        'TolX', 1e-12);

    geometryScale = max([ ...
        1; ...
        projectileRadius; ...
        abs(obst(:))]);

    gapTolerance = 1e-10 * max(geometryScale);

    %% Search trajectory intervals in chronological order

    nIntervals = numel(t) - 1;

    for i = 1:nIntervals

        t0 = t(i);
        t1 = t(i + 1);

        dt = t1 - t0;

        p0 = states(i, 1:3).';
        p1 = states(i + 1, 1:3).';

        v0 = states(i, 4:6).';
        v1 = states(i + 1, 4:6).';

        %% Find earliest collision with any obstacle in this interval

        earliestFraction = Inf;
        earliestObstacle = NaN;

        for j = 1:size(obst, 1)

            obstacleCenter = obst(j, 1:2).';
            obstacleRadius = obst(j, 3);
            obstacleHeight = obst(j, 4);

            % Signed separation between the projectile sphere and
            % the finite cylinder.

            gapFunction = @(s) cylinderClearance( ...
                hermitePosition(s, p0, p1, v0, v1, dt), ...
                surfacePoint, podiumBasis, ...
                obstacleCenter, obstacleRadius, ...
                obstacleHeight, projectileRadius);

            %% Find earliest contact within this interval

            [found, fraction] = findFirstContactOnInterval( ...
                gapFunction, subdivisionsPerInterval, ...
                gapTolerance, fzeroOptions, fminOptions);

            if found && fraction < earliestFraction

                earliestFraction = fraction;
                earliestObstacle = j;

            end

        end

        %% Record collision if one occurred in this interval

        if ~isnan(earliestObstacle)

            j = earliestObstacle;

            fraction = earliestFraction;

            % Reconstruct the projectile's state at collision.

            impactPosition = hermitePosition( ...
                fraction, p0, p1, v0, v1, dt);

            impactVelocity = hermiteVelocity( ...
                fraction, p0, p1, v0, v1, dt);

            % Transform projectile centre into podium coordinates.

            localPosition = podiumBasis' * ...
                (impactPosition - surfacePoint);

            obstacleCenter = obst(j, 1:2).';
            obstacleRadius = obst(j, 3);
            obstacleHeight = obst(j, 4);

            % Find the closest point on the solid cylinder.

            closestPointLocal = closestPointOnCylinder( ...
                localPosition, obstacleCenter, ...
                obstacleRadius, obstacleHeight);

            separation = localPosition - closestPointLocal;

            separationDistance = norm(separation);

            %% Calculate contact normal

            if separationDistance > gapTolerance

                normalLocal = separation / separationDistance;

                normalWorld = podiumBasis * normalLocal;

                obstaclePointWorld = surfacePoint + ...
                    podiumBasis * closestPointLocal;

            else

                % If the projectile begins inside the solid cylinder,
                % a unique outward contact normal is not available.

                normalWorld = NaN(3, 1);
                obstaclePointWorld = NaN(3, 1);

            end

            %% Store collision information

            collision.found = true;

            collision.time = t0 + fraction * dt;

            collision.position = impactPosition;
            collision.velocity = impactVelocity;

            collision.obstacleIndex = j;

            collision.obstaclePoint = obstaclePointWorld;
            collision.normal = normalWorld;

            collision.localPosition = localPosition;

            collision.clearance = ...
                separationDistance - projectileRadius;

            collision.segmentIndex = i;
            collision.fraction = fraction;

            collision.initialOverlap = ...
                (i == 1 && fraction == 0 && ...
                collision.clearance < -gapTolerance);

            % Trajectory intervals are processed chronologically.
            % Therefore, this is the earliest detected collision.

            return;

        end

    end

end


%% HELPER: HERMITE POSITION

function p = hermitePosition(s, p0, p1, v0, v1, dt)
%HERMITEPOSITION Cubic Hermite position interpolation.

    h00 = 2*s^3 - 3*s^2 + 1;
    h10 = s^3 - 2*s^2 + s;
    h01 = -2*s^3 + 3*s^2;
    h11 = s^3 - s^2;

    p = h00*p0 + h10*dt*v0 + ...
        h01*p1 + h11*dt*v1;

end


%% HELPER: HERMITE VELOCITY

function v = hermiteVelocity(s, p0, p1, v0, v1, dt)
%HERMITEVELOCITY Derivative of cubic Hermite position interpolation.

    dh00 = 6*s^2 - 6*s;
    dh10 = 3*s^2 - 4*s + 1;
    dh01 = -6*s^2 + 6*s;
    dh11 = 3*s^2 - 2*s;

    v = (dh00*p0 + dh01*p1)/dt + ...
        dh10*v0 + dh11*v1;

end


%% HELPER: DISTANCE TO FINITE CYLINDER

function gap = cylinderClearance( ...
    worldPosition, surfacePoint, podiumBasis, ...
    obstacleCenter, obstacleRadius, obstacleHeight, projectileRadius)
%CYLINDERCLEARANCE Distance from projectile centre to solid cylinder
% minus projectile radius.
%
% A positive result means separated.
% Zero means tangent contact.
% A negative result means the projectile intersects the cylinder.

    localPosition = podiumBasis' * ...
        (worldPosition - surfacePoint);

    closestPoint = closestPointOnCylinder( ...
        localPosition, obstacleCenter, ...
        obstacleRadius, obstacleHeight);

    distance = norm(localPosition - closestPoint);

    gap = distance - projectileRadius;

end


%% HELPER: CLOSEST POINT ON CYLINDER

function closestPoint = closestPointOnCylinder( ...
    localPosition, obstacleCenter, obstacleRadius, obstacleHeight)
%CLOSESTPOINTONCYLINDER Closest point on a finite solid cylinder.
%
% Cylinder axis is local z, extending from z = 0 to z = obstacleHeight.

    relativeXY = localPosition(1:2) - obstacleCenter;

    radialDistance = norm(relativeXY);

    %% Closest point in horizontal plane

    if radialDistance > obstacleRadius

        closestXY = obstacleCenter + ...
            obstacleRadius * relativeXY / radialDistance;

    else

        closestXY = localPosition(1:2);

    end

    %% Closest point along cylinder axis

    closestZ = min(max(localPosition(3), 0), obstacleHeight);

    closestPoint = [closestXY; closestZ];

end


%% HELPER: FIND FIRST CONTACT WITHIN ONE INTERVAL

function [found, contactFraction] = findFirstContactOnInterval( ...
    gapFunction, nSubdivisions, gapTolerance, ...
    fzeroOptions, fminOptions)
%FINDFIRSTCONTACTONINTERVAL Find earliest cylinder contact in [0,1].
%
% Searches small subintervals for:
%   1. A positive-to-negative crossing.
%   2. A local minimum reaching the contact tolerance.
%
% The second condition allows approximate detection of grazing contact,
% where the clearance may touch zero without changing sign.

    found = false;
    contactFraction = NaN;

    sampleGrid = linspace(0, 1, nSubdivisions + 1);

    gapValues = zeros(size(sampleGrid));

    for k = 1:numel(sampleGrid)

        gapValues(k) = gapFunction(sampleGrid(k));

    end

    %% Search subintervals in chronological order

    for k = 1:nSubdivisions

        a = sampleGrid(k);
        b = sampleGrid(k + 1);

        gapA = gapValues(k);
        gapB = gapValues(k + 1);

        %% Already touching or inside at interval start

        if gapA <= gapTolerance

            found = true;
            contactFraction = a;

            return;

        end

        %% Ordinary crossing

        if gapB <= 0

            contactFraction = fzero( ...
                gapFunction, [a, b], fzeroOptions);

            found = true;

            return;

        end

        %% Check for a local minimum between the endpoints

        [minimumFraction, minimumGap] = fminbnd( ...
            gapFunction, a, b, fminOptions);

        if minimumGap <= gapTolerance

            if minimumGap < 0

                % A crossing occurred before the local minimum.
                % Refine the first positive-to-negative crossing.

                contactFraction = fzero( ...
                    gapFunction, [a, minimumFraction], fzeroOptions);

            else

                % Approximate tangential contact.
                % The clearance reaches zero without a sign change.

                contactFraction = minimumFraction;

            end

            found = true;

            return;

        end

    end

end