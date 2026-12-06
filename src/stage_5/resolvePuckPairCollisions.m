function [positions, velocities, nPair] = ...
    resolvePuckPairCollisions(positions, velocities, puckRadius)
% Resolve overlapping puck pairs using equal-mass elastic collisions.
%
% Extracted from the puck-puck collision block in
% simulateScenarioC.m.
%
% Inputs:
%   positions  - Nx2 puck positions [m]
%   velocities - Nx2 puck velocities [m/s]
%   puckRadius - Common puck radius [m]
%
% Outputs:
%   positions  - Updated positions of all pucks [m]
%   velocities - Updated velocities of all pucks [m/s]
%   nPair      - Number of pairs receiving a velocity impulse
%
% IMPORTANT DESIGN NOTE:
% The original Scenario 4C implementation embedded collision detection
% and resolution directly inside the simulation timestep loop.
%
% This made collision resolution:
%   - Inaccessible as an independent function.
%   - Difficult to test independently.
%   - Coupled to the internal variables of simulateScenarioC.
%
% This extraction makes the collision operation reusable and testable.
%
% NUMERICAL LIMITATIONS INHERITED FROM THE ORIGINAL IMPLEMENTATION:
%   1. Overlaps are detected at discrete timesteps, not through
%      continuous-time collision prediction.
%   2. Candidate pairs are processed sequentially, so the result of
%      multiple simultaneous contacts can depend on pair ordering.
%   3. Exactly coincident puck centers are skipped because their
%      contact normal is undefined.
%   4. Positional overlap correction is applied even when pucks
%      are already separating.
%
% The original collision algorithm is intentionally preserved here.

%% 1. Validate inputs

validateattributes(positions, {'numeric'}, ...
    {'real', 'finite', '2d', 'ncols', 2});

validateattributes(velocities, {'numeric'}, ...
    {'real', 'finite', '2d', 'ncols', 2});

validateattributes(puckRadius, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});

if ~isequal(size(positions), size(velocities))
    error('Positions and velocities must have identical dimensions.');
end

N = size(positions, 1);

nPair = 0;

if N < 2
    return;
end

%% 2. Identify overlapping pairs

diameter = 2 * puckRadius;
diameterSquared = diameter^2;

dx = positions(:,1) - positions(:,1).';
dy = positions(:,2) - positions(:,2).';

distanceSquared = dx.^2 + dy.^2;

pairMask = triu(distanceSquared < diameterSquared, 1);

[I, J] = find(pairMask);

%% 3. Resolve candidate pairs sequentially

for q = 1:numel(I)

    i = I(q);
    j = J(q);

    dx = positions(i,1) - positions(j,1);
    dy = positions(i,2) - positions(j,2);

    d = hypot(dx, dy);

    % No unique collision normal exists for coincident centers.
    if d == 0
        continue;
    end

    % Contact normal, pointing from puck j toward puck i.
    nx = dx / d;
    ny = dy / d;

    % Relative velocity along the contact normal.
    vn = (velocities(i,1) - velocities(j,1)) * nx + ...
         (velocities(i,2) - velocities(j,2)) * ny;

    %% Elastic velocity update

    if vn < 0

        % Exchange the normal components of the equal-mass pucks.
        velocities(i,1) = velocities(i,1) - vn * nx;
        velocities(i,2) = velocities(i,2) - vn * ny;

        velocities(j,1) = velocities(j,1) + vn * nx;
        velocities(j,2) = velocities(j,2) + vn * ny;

        nPair = nPair + 1;

    end

    %% Positional overlap correction

    overlap = (diameter - d) / 2;

    positions(i,1) = positions(i,1) + overlap * nx;
    positions(i,2) = positions(i,2) + overlap * ny;

    positions(j,1) = positions(j,1) - overlap * nx;
    positions(j,2) = positions(j,2) - overlap * ny;

end

end