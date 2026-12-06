function result = evaluateShot( ...
    impactPosition, puckPositions, projectileRadius, puckRadius)
%EVALUATESHOT Determine whether a projectile hits any puck at impact.
%
% Inputs:
%   impactPosition    - Projectile centre position at impact (3-element vector)
%   puckPositions     - N-by-3 matrix of puck centre positions
%   projectileRadius  - Projectile radius
%   puckRadius        - Puck radius
%
% Output:
%   result            - Struct containing:
%       hit                  - Whether any puck was hit
%       hitPuckIndices       - Indices of all hit pucks
%       nearestPuckIndex     - Index of the nearest puck
%       nearestDistance      - Distance to the nearest puck
%       collisionDistance    - Sum of the two radii
%       nearestClearance     - Nearest distance minus collision distance
%       distances            - Distances to all puck centres
%
% Collision model:
%   A hit occurs when the distance between the projectile centre and
%   a puck centre is less than or equal to the sum of their radii.
%
% Notes:
%   This function is scenario-independent. It only evaluates the
%   instantaneous geometry supplied to it.

    %% Validate inputs

    validateattributes(impactPosition, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(puckPositions, {'numeric'}, ...
        {'real', 'finite', '2d'});

    validateattributes(projectileRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(puckRadius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    if size(puckPositions, 2) ~= 3
        error('puckPositions must be an N-by-3 matrix.');
    end

    impactPosition = impactPosition(:).';

    %% Calculate distances to all puck centres

    displacement = puckPositions - impactPosition;

    distances = sqrt(sum(displacement.^2, 2));

    collisionDistance = projectileRadius + puckRadius;

    %% Determine hit status

    hitPuckIndices = find(distances <= collisionDistance);

    %% Find nearest puck

    if isempty(distances)

        nearestPuckIndex = NaN;
        nearestDistance = Inf;

    else

        [nearestDistance, nearestPuckIndex] = min(distances);

    end

    %% Store results

    result = struct();

    result.hit = ~isempty(hitPuckIndices);
    result.hitPuckIndices = hitPuckIndices;

    result.nearestPuckIndex = nearestPuckIndex;
    result.nearestDistance = nearestDistance;

    result.collisionDistance = collisionDistance;
    result.nearestClearance = nearestDistance - collisionDistance;

    result.distances = distances;

end