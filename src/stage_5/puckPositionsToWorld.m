function [worldPos, B] = puckPositionsToWorld( ...
    localPos, arenaCenter, podiumTiltDeg, ...
    downhillAzimuthDeg, puckRadius)
% Convert local puck positions into the Stage 3 world frame.
%
% Inputs:
%   localPos           - Nx2 local puck coordinates [m]
%   arenaCenter        - [x; y; z] world coordinates of arena center [m]
%   podiumTiltDeg      - Podium tilt angle [degrees]
%                        Omit or use [] for horizontal Scenario A/B
%   downhillAzimuthDeg - Horizontal downhill direction [degrees]
%   puckRadius         - Optional offset above podium surface [m]
%
% Outputs:
%   worldPos - Nx3 world coordinates [m]
%   B        - Coordinate basis vectors:
%              B.ex = local x direction
%              B.ey = local y direction
%              B.n  = surface normal
%
% Flat arena convention (Scenario A/B):
%   local x -> world x
%   local y -> world z
%   world y remains constant.
%
% Tilted arena convention (Scenario C):
%   local x = across the slope
%   local y = uphill along the slope

%% 1. Validate inputs

validateattributes(localPos, {'numeric'}, ...
    {'real', 'finite', '2d', 'ncols', 2});

validateattributes(arenaCenter, {'numeric'}, ...
    {'real', 'finite', 'vector', 'numel', 3});

arenaCenter = arenaCenter(:);

if nargin < 5 || isempty(puckRadius)
    puckRadius = 0;
end

validateattributes(puckRadius, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

%% 2. Construct coordinate basis

up = [0; 1; 0];

% Default horizontal configuration: Scenario A/B.
% Also handles an explicitly zero-degree tilt.

if nargin < 3 || isempty(podiumTiltDeg) || podiumTiltDeg == 0

    B.ex = [1; 0; 0];
    B.ey = [0; 0; 1];
    B.n = up;

else

    validateattributes(podiumTiltDeg, {'numeric'}, ...
        {'real', 'finite', 'scalar', '>', -90, '<', 90});

    if nargin < 4 || isempty(downhillAzimuthDeg)
        error(['A downhill azimuth is required when ', ...
            'the podium is tilted.']);
    end

    validateattributes(downhillAzimuthDeg, {'numeric'}, ...
        {'real', 'finite', 'scalar'});

    % Horizontal downhill direction
    downhill = [
        cosd(downhillAzimuthDeg);
        0;
        sind(downhillAzimuthDeg)
    ];

    uphill = -downhill;

    c = cosd(podiumTiltDeg);
    s = sind(podiumTiltDeg);

    % Local coordinate frame in world coordinates
    B.ex = [-uphill(3); 0; uphill(1)];
    B.ey = c * uphill + s * up;
    B.n = c * up - s * uphill;

end

B.center = arenaCenter;

%% 3. Transform positions

nPucks = size(localPos, 1);

worldPos = ...
    repmat(arenaCenter.', nPucks, 1) + ...
    localPos(:,1) * B.ex.' + ...
    localPos(:,2) * B.ey.' + ...
    puckRadius * B.n.';

end