function impact = findProjectileSurfaceImpact( ...
    t, states, surfacePoint, surfaceNormal, projectileRadius)
%FINDPROJECTILESURFACEIMPACT Find the first projectile contact with a plane.
%
% Inputs:
%   t                - N-element vector of trajectory times
%   states           - N-by-6 trajectory state matrix:
%                      [x, y, z, vx, vy, vz]
%   surfacePoint     - 3-element point on the surface
%   surfaceNormal    - 3-element surface normal, pointing toward the
%                      projectile's initial side of the surface
%   projectileRadius - Projectile radius
%
% Output:
%   impact           - Struct containing:
%       found        - Whether a surface contact was detected
%       time         - Time of first contact
%       position     - Projectile centre at contact (3-by-1)
%       velocity     - Projectile velocity at contact (3-by-1)
%       intervalIndex - Index of the trajectory interval containing contact
%       fraction     - Contact location within that interval [0, 1]
%
% Uses cubic Hermite interpolation between trajectory samples. The
% position and velocity at each endpoint are used to refine the contact
% location between ODE output samples.

    %% Validate inputs

    validateattributes(t, {'numeric'}, ...
    {'real', 'finite', 'vector', 'nonempty'});

    if numel(t) < 2
        error('At least two trajectory samples are required.');
    end

    validateattributes(states, {'numeric'}, ...
        {'real', 'finite', '2d', 'ncols', 6});

    validateattributes(surfacePoint, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surfaceNormal, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(projectileRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    t = t(:);
    surfacePoint = surfacePoint(:);
    surfaceNormal = surfaceNormal(:);

    if size(states, 1) ~= numel(t)
        error('t and states must contain the same number of samples.');
    end

    if any(diff(t) <= 0)
        error('Trajectory times must be strictly increasing.');
    end

    validateattributes(t, {'numeric'}, ...
    {'real', 'finite', 'vector', 'nonempty'});

    if numel(t) < 2
        error('At least two trajectory samples are required.');
    end

    normalMagnitude = norm(surfaceNormal);

    if normalMagnitude == 0
        error('surfaceNormal must be nonzero.');
    end

    surfaceNormal = surfaceNormal / normalMagnitude;

    %% Calculate signed separation from the contact surface

    positions = states(:, 1:3);

    signedGap = ...
        (positions - surfacePoint.') * surfaceNormal ...
        - projectileRadius;

    % This search assumes the projectile starts above the contact surface.
    if signedGap(1) <= 0
        error(['The projectile must start above the contact surface. ' ...
               'Check the surface normal and initial position.']);
    end

    %% Find the first downward crossing

    crossingIndex = find( ...
        signedGap(1:end-1) > 0 & signedGap(2:end) <= 0, ...
        1, 'first');

    impact = struct( ...
        'found', false, ...
        'time', NaN, ...
        'position', NaN(3, 1), ...
        'velocity', NaN(3, 1), ...
        'intervalIndex', NaN, ...
        'fraction', NaN);

    if isempty(crossingIndex)
        return;
    end

    %% Get interval endpoint states

    i = crossingIndex;

    t0 = t(i);
    t1 = t(i + 1);
    dt = t1 - t0;

    p0 = states(i, 1:3).';
    p1 = states(i + 1, 1:3).';

    v0 = states(i, 4:6).';
    v1 = states(i + 1, 4:6).';

    %% Refine contact time using cubic Hermite interpolation

    gapFunction = @(s) ...
        dot(hermitePosition(s, p0, p1, v0, v1, dt) ...
        - surfacePoint, surfaceNormal) - projectileRadius;

    fraction = fzero(gapFunction, [0, 1]);

    impactPosition = ...
        hermitePosition(fraction, p0, p1, v0, v1, dt);

    impactVelocity = ...
        hermiteVelocity(fraction, p0, p1, v0, v1, dt);

    %% Store result

    impact.found = true;
    impact.time = t0 + fraction * dt;
    impact.position = impactPosition;
    impact.velocity = impactVelocity;
    impact.intervalIndex = i;
    impact.fraction = fraction;

end


function p = hermitePosition(s, p0, p1, v0, v1, dt)

    h00 = 2*s^3 - 3*s^2 + 1;
    h10 = s^3 - 2*s^2 + s;
    h01 = -2*s^3 + 3*s^2;
    h11 = s^3 - s^2;

    p = h00*p0 + h10*dt*v0 + h01*p1 + h11*dt*v1;

end


function v = hermiteVelocity(s, p0, p1, v0, v1, dt)

    dh00 = 6*s^2 - 6*s;
    dh10 = 3*s^2 - 4*s + 1;
    dh01 = -6*s^2 + 6*s;
    dh11 = 3*s^2 - 2*s;

    v = (dh00*p0 + dh01*p1)/dt ...
        + dh10*v0 + dh11*v1;

end