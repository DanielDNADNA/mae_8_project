
function candidates = rankOccupancyCandidates( ...
    occupancy, obstacles, projectileRadius, ...
    maxCandidatesPerBin, minimumSpacing, minimumProbability)
%RANKOCCUPANCYCANDIDATES Extract spatially distinct high-occupancy
% impact locations from each temporal occupancy window.
%
% Candidates are ranked by occupancy probability.
% Nearby grid cells are suppressed to avoid duplicate targets.
%
% Obstacles are used to reject target locations whose projectile
% center would overlap an obstacle at impact. Full trajectory
% clearance must still be checked separately.

    if nargin < 2 || isempty(obstacles)
        obstacles = zeros(0,4);
    end

    if nargin < 4 || isempty(maxCandidatesPerBin)
        maxCandidatesPerBin = 10;
    end

    if nargin < 5 || isempty(minimumSpacing)
        minimumSpacing = 0.5;
    end

    if nargin < 6 || isempty(minimumProbability)
        minimumProbability = 0;
    end

    validateattributes(projectileRadius, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(maxCandidatesPerBin, {'numeric'}, ...
        {'real','finite','scalar','integer','positive'});

    validateattributes(minimumSpacing, {'numeric'}, ...
        {'real','finite','scalar','nonnegative'});

    validateattributes(minimumProbability, {'numeric'}, ...
        {'real','finite','scalar','>=',0,'<=',1});

    if ~isempty(obstacles) && size(obstacles,2) ~= 4
        error('Obstacles must have four columns.');
    end

    %% 1. Prepare candidate storage

    candidateRows = zeros(0,8);

    nBins = numel(occupancy.timeBinEdges)-1;

    %% 2. Process each temporal window independently

    for b = 1:nBins

        P = occupancy.probabilityByTimeBin(:,:,b);

        valid = occupancy.insideArena & ...
            isfinite(P) & ...
            P >= minimumProbability;

        %% 2A. Exclude obstacle-overlapping impact locations

        for j = 1:size(obstacles,1)

            obstacleDistance = hypot( ...
                occupancy.U-obstacles(j,1), ...
                occupancy.V-obstacles(j,2));

            requiredClearance = ...
                obstacles(j,3)+projectileRadius;

            valid = valid & ...
                (obstacleDistance >= requiredClearance);

        end

        %% 2B. Sort spatial cells by occupancy

        validIndices = find(valid);

        if isempty(validIndices)
            continue;
        end

        probabilities = P(validIndices);

        [~,order] = sort(probabilities,'descend');

        sortedIndices = validIndices(order);

        selectedLocations = zeros(0,2);

        selectedCount = 0;

        %% 2C. Suppress spatially redundant candidates

        for k = 1:numel(sortedIndices)

            linearIndex = sortedIndices(k);

            [row,col] = ind2sub(size(P),linearIndex);

            u = occupancy.uGrid(col);
            v = occupancy.vGrid(row);

            candidatePosition = [u,v];

            if ~isempty(selectedLocations)

                distances = vecnorm( ...
                    selectedLocations-candidatePosition,2,2);

                if any(distances < minimumSpacing)
                    continue;
                end

            end

            probability = P(row,col);

            selectedCount = selectedCount+1;

            selectedLocations(end+1,:) = candidatePosition;

            candidateRows(end+1,:) = [ ...
                0, ...
                selectedCount, ...
                b, ...
                occupancy.timeBinEdges(b), ...
                occupancy.timeBinEdges(b+1), ...
                u, ...
                v, ...
                probability];

            % Store probability separately below.
            candidateRows(end,8) = probability;

            if selectedCount >= maxCandidatesPerBin
                break;
            end

        end

    end

    %% 3. Construct and globally rank candidate table

    if isempty(candidateRows)

        candidates = table();

        warning('No occupancy candidates met the selection criteria.');

        return;

    end

    candidates = array2table(candidateRows, ...
        'VariableNames',{ ...
        'OverallRank', ...
        'WindowRank', ...
        'TimeBin', ...
        'ArrivalStart_s', ...
        'ArrivalEnd_s', ...
        'U_m', ...
        'V_m', ...
        'OccupancyProbability'});

    candidates = sortrows( ...
        candidates,'OccupancyProbability','descend');

    candidates.OverallRank = (1:height(candidates)).';

end
