function st = scenarioCStateAtTime( ...
    S, tq, arenaRadius, puckRadius, gravityAlongSlope, ...
    podiumCenter, podiumTiltDeg, downhillAzimuthDeg)
% Reconstruct Scenario C puck states at arbitrary times.
%
% Adapted from Stage 4C's puckStateAtTimeC.m.
%
% Inputs:
%   S                  - Output of simulateScenarioC
%   tq                 - Query times [s]
%   arenaRadius        - Physical podium radius [m]
%   puckRadius         - Puck radius [m]
%   gravityAlongSlope  - Gravity magnitude along the slope [m/s^2]
%   podiumCenter       - World coordinates of podium center [m]
%   podiumTiltDeg      - Podium tilt [degrees]
%   downhillAzimuthDeg - Horizontal downhill direction [degrees]
%
% Outputs:
%   st.t          - Query times                  (nQ x 1)
%   st.x, st.y    - Local puck positions         (nQ x N)
%   st.vx, st.vy  - Local puck velocities        (nQ x N)
%   st.world      - World positions              (3 x N x nQ)
%   st.worldVel   - World velocities             (3 x N x nQ)
%   st.wallProjected - Positions requiring correction (nQ x N)
%   st.B          - Podium coordinate basis
%
% Assumes free flight under constant acceleration between records.
% Collisions between records are not explicitly reconstructed.

%% 1. Validate inputs

requiredFields = {'t', 'X', 'Y', 'VX', 'VY'};

for k = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{k})
        error('Missing simulation output field: S.%s', ...
            requiredFields{k});
    end
end

validateattributes(tq, {'numeric'}, ...
    {'real', 'finite', 'vector', 'nonempty'});

validateattributes(arenaRadius, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});

validateattributes(puckRadius, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive', '<', arenaRadius});

validateattributes(gravityAlongSlope, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

validateattributes(podiumCenter, {'numeric'}, ...
    {'real', 'finite', 'vector', 'numel', 3});

validateattributes(podiumTiltDeg, {'numeric'}, ...
    {'real', 'finite', 'scalar', '>', -90, '<', 90});

validateattributes(downhillAzimuthDeg, {'numeric'}, ...
    {'real', 'finite', 'scalar'});

%% 2. Extract simulation data

t = S.t(:);
tq = tq(:);

N = size(S.X, 2);
Re = arenaRadius - puckRadius;

if numel(t) < 2 || any(diff(t) <= 0)
    error('Simulation timestamps must be strictly increasing.');
end

if size(S.X, 1) ~= numel(t) || ...
        ~isequal(size(S.Y), size(S.X)) || ...
        ~isequal(size(S.VX), size(S.X)) || ...
        ~isequal(size(S.VY), size(S.X))

    error('Inconsistent dimensions in simulation output.');
end

if any(tq < t(1) | tq > t(end))
    error('Query time outside simulation interval [%g, %g] s.', ...
        t(1), t(end));
end

%% 3. Find preceding recorded state

% Last recorded index at or before each query time.
k = sum(t.' <= tq, 2);

% Elapsed time since preceding record.
h = tq - t(k);

st.t = tq;

%% 4. Reconstruct local positions and velocities

% Exact free flight under constant along-slope acceleration.

st.x = S.X(k,:) + S.VX(k,:) .* h;

st.y = S.Y(k,:) + S.VY(k,:) .* h ...
    - 0.5 * gravityAlongSlope * h.^2;

st.vx = S.VX(k,:);

st.vy = S.VY(k,:) - gravityAlongSlope * h;

%% 5. Correct positions outside the effective arena

rr = hypot(st.x, st.y);

st.wallProjected = rr > Re;

scale = ones(size(rr));
scale(st.wallProjected) = Re ./ rr(st.wallProjected);

st.x = st.x .* scale;
st.y = st.y .* scale;

%% 6. Construct podium coordinate basis

[~, st.B] = puckPositionsToWorld( ...
    [0 0], podiumCenter, podiumTiltDeg, downhillAzimuthDeg);

%% 7. Transform positions and velocities into world coordinates

nQ = numel(tq);

st.world = zeros(3, N, nQ);
st.worldVel = zeros(3, N, nQ);

for q = 1:nQ

    % Local positions: one puck per row.
    localPos = [st.x(q,:).', st.y(q,:).'];

    % Transform positions into world coordinates.
    worldPos = puckPositionsToWorld( ...
        localPos, podiumCenter, ...
        podiumTiltDeg, downhillAzimuthDeg);

    st.world(:,:,q) = worldPos.';

    % Local velocities.
    localVel = [st.vx(q,:).', st.vy(q,:).'];

    % Transform velocities into world coordinates.
    worldVel = ...
        localVel(:,1) .* st.B.ex(:).' + ...
        localVel(:,2) .* st.B.ey(:).';

    st.worldVel(:,:,q) = worldVel.';

end

end