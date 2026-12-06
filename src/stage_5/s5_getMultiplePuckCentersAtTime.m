function centers = s5_getMultiplePuckCentersAtTime( ...
    puckHistories, queryTime, ...
    arenaRadius, puckRadius, arenaCenter, ...
    podiumTiltDeg, downhillAzimuthDeg, gravityAlongSlope)
%S5_GETMULTIPLEPUCKCENTERSATTIME Return all puck centers at a given time.
%
% OUTPUT:
%   centers: N-by-3 matrix of world-coordinate puck centers.


    numPucks = numel(puckHistories);

    centers = zeros(numPucks, 3);

    for i = 1:numPucks

        center = getPuckCentersAtTime( ...
            puckHistories{i}, ...
            queryTime, ...
            arenaRadius, ...
            puckRadius, ...
            arenaCenter, ...
            podiumTiltDeg, ...
            downhillAzimuthDeg, ...
            gravityAlongSlope);

        center = center(:).';

        if numel(center) ~= 3 || any(~isfinite(center))

            error('Invalid position returned for puck %d.', i);

        end

        centers(i,:) = center;

    end

end