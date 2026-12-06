function [worldPos, B] = puckPositionWorldAtTime( ...
    puckPos, puckVel, puckTime, queryTimes, arenaCenter, ...
    podiumTiltDeg, downhillAzimuthDeg, puckRadius)
% Evaluate a puck trajectory and convert positions into world coordinates.
%
% Inputs:
%   puckPos            - Local positions at collisions [m]
%   puckVel            - Velocities immediately after collisions [m/s]
%   puckTime           - Collision timestamps [s]
%   queryTimes         - Requested evaluation times [s]
%   arenaCenter        - Arena center in world coordinates [m]
%   podiumTiltDeg      - Optional podium tilt [degrees]
%   downhillAzimuthDeg - Optional horizontal downhill direction [degrees]
%   puckRadius         - Optional offset along surface normal [m]
%
% Outputs:
%   worldPos - Mx3 world positions [m]
%   B        - Coordinate basis vectors

%% Evaluate local trajectory

localPos = puckPositionAtTime( ...
    puckPos, puckVel, puckTime, queryTimes);

%% Transform into world coordinates

if nargin < 6
    [worldPos, B] = puckPositionsToWorld( ...
        localPos, arenaCenter);
elseif nargin < 7
    [worldPos, B] = puckPositionsToWorld( ...
        localPos, arenaCenter, podiumTiltDeg);
elseif nargin < 8
    [worldPos, B] = puckPositionsToWorld( ...
        localPos, arenaCenter, podiumTiltDeg, downhillAzimuthDeg);
else
    [worldPos, B] = puckPositionsToWorld( ...
        localPos, arenaCenter, podiumTiltDeg, ...
        downhillAzimuthDeg, puckRadius);
end

end