function [results, bestShot] = runScenarioCSearch( ...
    cfg, scenario, ensemble, candidateTable, ...
    processed_wind_data, wind_time_origin, numCandidates)
%RUNSCENARIOCSEARCH
% Search high-occupancy Scenario C targets using the actual projectile model.
%
% Procedure:
%   1. Select the highest-ranked occupancy candidates.
%   2. Solve projectile launch angles for each target.
%   3. Adjust firing time to place impact inside the candidate arrival window.
%   4. Forward-simulate and validate the projectile trajectory.
%   5. Evaluate statistical hit probability across puck-system realizations.
%
% Wind affects projectile trajectories only. The puck ensemble is unchanged.
%
% Inputs:
%   cfg                 - Stage 5 project configuration
%   scenario            - Prepared Scenario C
%   ensemble            - Independent puck-system ensemble
%   candidateTable      - Output of rankOccupancyCandidates
%   processed_wind_data - Processed projectile wind data
%   wind_time_origin    - Wind-data reference timestamp
%   numCandidates       - Number of candidates to test (default 10)
%
% Outputs:
%   results             - Table containing all candidate results
%   bestShot            - Highest-probability validated candidate

%% 1. Validate inputs

if nargin < 7 || isempty(numCandidates)
    numCandidates = 10;
end

if ~istable(candidateTable) || height(candidateTable) == 0
    error('candidateTable must be a nonempty table.');
end

validateattributes(numCandidates, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});

requiredCandidateFields = { ...
    'OverallRank', ...
    'TimeBin', ...
    'ArrivalStart_s', ...
    'ArrivalEnd_s', ...
    'U_m', ...
    'V_m', ...
    'OccupancyProbability'};

for k = 1:numel(requiredCandidateFields)

    if ~ismember(requiredCandidateFields{k}, ...
            candidateTable.Properties.VariableNames)

        error('Candidate table is missing field: %s', ...
            requiredCandidateFields{k});

    end
end

requiredScenarioFields = { ...
    'fireTimeRange', ...
    'projectileTspan', ...
    'launcherPosition', ...
    'surfacePoint', ...
    'surfaceNormal', ...
    'projectileRadius', ...
    'puckRadius', ...
    'podiumBasis', ...
    'puckStateFcn', ...
    'obstacles'};

for k = 1:numel(requiredScenarioFields)

    if ~isfield(scenario, requiredScenarioFields{k})
        error('Scenario is missing field: %s', ...
            requiredScenarioFields{k});
    end

end

if ~isfield(ensemble, 'numRealizations') || ...
        ~isfield(ensemble, 'sampledPuckPositions') || ...
        ~isfield(ensemble, 'stateSampleTimes')

    error('Ensemble is missing required sampled-state information.');

end

%% 2. Select candidates

numCandidates = min(numCandidates, height(candidateTable));

candidateTable = candidateTable(1:numCandidates, :);

fireTimeRange = scenario.fireTimeRange(:).';

if numel(fireTimeRange) ~= 2 || ...
        fireTimeRange(2) < fireTimeRange(1)

    error('Invalid scenario.fireTimeRange.');

end

realizationIndices = 1:ensemble.numRealizations;

% Timing controls.
maxTimingIterations = 6;

%% 3. Initialize result storage

OverallRank = candidateTable.OverallRank;
TimeBin = candidateTable.TimeBin;

ArrivalWindowStart = candidateTable.ArrivalStart_s;
ArrivalWindowEnd = candidateTable.ArrivalEnd_s;

TargetU = candidateTable.U_m;
TargetV = candidateTable.V_m;

OccupancyScore = candidateTable.OccupancyProbability;

FireTime = nan(numCandidates, 1);
FlightTime = nan(numCandidates, 1);
ActualArrivalTime = nan(numCandidates, 1);

ActualImpactU = nan(numCandidates, 1);
ActualImpactV = nan(numCandidates, 1);

TargetResidual = nan(numCandidates, 1);

HitProbability = nan(numCandidates, 1);
HitCount = nan(numCandidates, 1);

CILower = nan(numCandidates, 1);
CIUpper = nan(numCandidates, 1);

NominalHit = nan(numCandidates, 1);
NearestClearance = nan(numCandidates, 1);

Status = repmat("pending", numCandidates, 1);
Message = strings(numCandidates, 1);

%% 4. Search candidate targets

fprintf('\n========================================\n');
fprintf('SCENARIO C PROJECTILE SEARCH\n');
fprintf('========================================\n');

fprintf('Candidates to test: %d\n', numCandidates);
fprintf('Puck-system realizations: %d\n', ...
    ensemble.numRealizations);

for candidateIndex = 1:numCandidates

    fprintf('\n----------------------------------------\n');
    fprintf('Candidate %d/%d (overall rank %d)\n', ...
        candidateIndex, numCandidates, OverallRank(candidateIndex));

    %% 4.1 Resolve target and arrival window

    targetUV = [ ...
        TargetU(candidateIndex), ...
        TargetV(candidateIndex)];

    arrivalStart = ArrivalWindowStart(candidateIndex);
    arrivalEnd = ArrivalWindowEnd(candidateIndex);

    desiredArrivalTime = mean([arrivalStart, arrivalEnd]);

    fprintf('Target: [%.4f, %.4f] m\n', targetUV);
    fprintf('Desired arrival window: %.2f to %.2f s\n', ...
        arrivalStart, arrivalEnd);

    %% 4.2 Solve launch angles and adjust firing time

    % Start at the earliest allowed firing time.
    fireTime = fireTimeRange(1);

    timingConverged = false;
    calibration = [];

    try

        for timingIteration = 1:maxTimingIterations

            calibration = findTargetLaunchAngles( ...
                cfg, ...
                processed_wind_data, ...
                wind_time_origin, ...
                scenario.projectileTspan, ...
                scenario.launcherPosition, ...
                scenario.surfacePoint, ...
                scenario.surfaceNormal, ...
                scenario.projectileRadius, ...
                scenario.podiumBasis, ...
                fireTime, ...
                targetUV);

            predictedArrivalTime = ...
                fireTime + calibration.impact_time;

            fprintf(['Timing iteration %d: fire %.3f s, ' ...
                'arrival %.3f s\n'], ...
                timingIteration, fireTime, predictedArrivalTime);

            % Accept the solution if it reaches the candidate's
            % actual arrival-time window.
            if predictedArrivalTime >= arrivalStart && ...
                    predictedArrivalTime <= arrivalEnd

                timingConverged = true;
                break;

            end

            % Correct the firing time to move toward the window center.
            timeCorrection = ...
                desiredArrivalTime - predictedArrivalTime;

            proposedFireTime = fireTime + timeCorrection;

            % Keep firing time inside the permitted interval.
            proposedFireTime = min(max(proposedFireTime, ...
                fireTimeRange(1)), fireTimeRange(2));

            if abs(proposedFireTime - fireTime) < 1e-6
                break;
            end

            fireTime = proposedFireTime;

        end

    catch ME

        Status(candidateIndex) = "calibration_error";
        Message(candidateIndex) = string(ME.message);

        fprintf('Calibration failed: %s\n', ME.message);
        continue;

    end

    if ~timingConverged

        Status(candidateIndex) = "timing_unreachable";

        Message(candidateIndex) = ...
            "Could not place impact inside the candidate arrival window.";

        fprintf('Candidate is not reachable in its arrival window.\n');
        continue;

    end

    %% 4.3 Store calibrated firing information

    FireTime(candidateIndex) = fireTime;

    FlightTime(candidateIndex) = calibration.impact_time;

    fprintf('Calibrated elevation: %.4f deg\n', ...
        calibration.theta_deg);

    fprintf('Calibrated azimuth: %.4f deg\n', ...
        calibration.azimuth_deg);

    %% 4.4 Forward-simulate the projectile

    launchTime = wind_time_origin + seconds(fireTime);

    try

        shot = simulateAndEvaluateShot( ...
            calibration.theta_deg, ...
            calibration.azimuth_deg, ...
            cfg, ...
            processed_wind_data, ...
            launchTime, ...
            scenario.projectileTspan, ...
            scenario.launcherPosition, ...
            scenario.surfacePoint, ...
            scenario.surfaceNormal, ...
            scenario.projectileRadius, ...
            scenario.puckRadius, ...
            fireTime, ...
            scenario.puckStateFcn, ...
            scenario.podiumBasis, ...
            scenario.obstacles);

    catch ME

        Status(candidateIndex) = "trajectory_error";
        Message(candidateIndex) = string(ME.message);

        fprintf('Forward simulation failed: %s\n', ME.message);
        continue;

    end

    %% 4.5 Validate the actual podium impact

    if ~isfield(shot, 'impact') || ...
            isempty(shot.impact) || ...
            ~shot.impact.found

        Status(candidateIndex) = "no_surface_impact";

        Message(candidateIndex) = ...
            "Forward trajectory did not reach the podium.";

        fprintf('No podium impact found.\n');
        continue;

    end

    if shot.obstacleBlockedShot

        Status(candidateIndex) = "obstacle_collision";

        Message(candidateIndex) = ...
            "Projectile was blocked by an obstacle.";

        fprintf('Projectile trajectory blocked by obstacle.\n');
        continue;

    end

    if ~strcmp(shot.status, 'evaluated')

        Status(candidateIndex) = "trajectory_invalid";
        Message(candidateIndex) = string(shot.status);

        fprintf('Trajectory status: %s\n', shot.status);
        continue;

    end

    %% 4.6 Calculate actual arrival time and impact coordinates

    actualArrivalTime = fireTime + shot.impact.time;

    ActualArrivalTime(candidateIndex) = actualArrivalTime;

    impactPosition = shot.impact.position(:);

    impactDisplacement = ...
        impactPosition - scenario.surfacePoint(:);

    actualImpactUV = [ ...
        dot(impactDisplacement, scenario.podiumBasis(:, 1)), ...
        dot(impactDisplacement, scenario.podiumBasis(:, 2))];

    ActualImpactU(candidateIndex) = actualImpactUV(1);
    ActualImpactV(candidateIndex) = actualImpactUV(2);

    TargetResidual(candidateIndex) = ...
        norm(actualImpactUV - targetUV);

    fprintf('Actual arrival time: %.4f s\n', actualArrivalTime);
    fprintf('Actual impact location: [%.4f, %.4f] m\n', ...
        actualImpactUV);

    % Ensure forward simulation agrees with the target's time window.
    if actualArrivalTime < arrivalStart || ...
            actualArrivalTime > arrivalEnd

        Status(candidateIndex) = "forward_timing_mismatch";

        Message(candidateIndex) = ...
            "Forward trajectory impact fell outside the arrival window.";

        fprintf('Forward impact missed the requested time window.\n');
        continue;

    end

    %% 4.7 Evaluate ensemble hit probability

    % Use the actual forward-simulated impact location, not the
    % ideal target coordinates, when evaluating statistical probability.

    try

        probabilityResult = evaluateEnsembleHitProbability( ...
            ensemble, ...
            actualImpactUV, ...
            actualArrivalTime, ...
            scenario.projectileRadius, ...
            scenario.puckRadius, ...
            realizationIndices);

    catch ME

        Status(candidateIndex) = "probability_error";
        Message(candidateIndex) = string(ME.message);

        fprintf('Ensemble evaluation failed: %s\n', ME.message);
        continue;

    end

    %% 4.8 Store probability and nominal validation results

    HitProbability(candidateIndex) = ...
        probabilityResult.hitProbability;

    HitCount(candidateIndex) = ...
        probabilityResult.hitCount;

    CILower(candidateIndex) = ...
        probabilityResult.confidenceInterval95(1);

    CIUpper(candidateIndex) = ...
        probabilityResult.confidenceInterval95(2);

    NominalHit(candidateIndex) = double(shot.hit);

    NearestClearance(candidateIndex) = ...
        shot.collision.nearestClearance;

    Status(candidateIndex) = "evaluated";

    Message(candidateIndex) = ...
        "Forward trajectory validated; ensemble probability evaluated.";

    fprintf('Nominal baseline hit: %d\n', shot.hit);

    fprintf('Ensemble hits: %d/%d\n', ...
        probabilityResult.hitCount, ...
        probabilityResult.numRealizations);

    fprintf('Ensemble hit probability: %.4f\n', ...
        probabilityResult.hitProbability);

    fprintf('95%% confidence interval: [%.4f, %.4f]\n', ...
        probabilityResult.confidenceInterval95);

end

%% 5. Construct the results table

results = table( ...
    OverallRank, ...
    TimeBin, ...
    ArrivalWindowStart, ...
    ArrivalWindowEnd, ...
    TargetU, ...
    TargetV, ...
    OccupancyScore, ...
    FireTime, ...
    FlightTime, ...
    ActualArrivalTime, ...
    ActualImpactU, ...
    ActualImpactV, ...
    TargetResidual, ...
    HitProbability, ...
    HitCount, ...
    CILower, ...
    CIUpper, ...
    NominalHit, ...
    NearestClearance, ...
    Status, ...
    Message);

%% 6. Select best validated shot

validResults = results(Status == "evaluated", :);

if isempty(validResults)

    bestShot = table();

    fprintf('\nNo candidate produced a valid forward trajectory.\n');

else

    % Primary ranking: ensemble hit probability.
    % Secondary ranking: occupancy score.
    rankedResults = sortrows(validResults, ...
        {'HitProbability', 'OccupancyScore'}, ...
        {'descend', 'descend'});

    bestShot = rankedResults(1, :);

    fprintf('\n========================================\n');
    fprintf('BEST SCENARIO C SHOT\n');
    fprintf('========================================\n');

    fprintf('Candidate rank: %d\n', bestShot.OverallRank);

    fprintf('Target: [%.4f, %.4f] m\n', ...
        bestShot.ActualImpactU, bestShot.ActualImpactV);

    fprintf('Firing time: %.4f s\n', bestShot.FireTime);

    fprintf('Arrival time: %.4f s\n', bestShot.ActualArrivalTime);

    fprintf('Hit probability: %.4f\n', ...
        bestShot.HitProbability);

    fprintf('95%% confidence interval: [%.4f, %.4f]\n', ...
        bestShot.CILower, bestShot.CIUpper);

    fprintf('Nominal baseline hit: %d\n', ...
        logical(bestShot.NominalHit));

end

%% 7. Display search summary

fprintf('\n========================================\n');
fprintf('SCENARIO C SEARCH SUMMARY\n');
fprintf('========================================\n');

fprintf('Candidates tested: %d\n', numCandidates);
fprintf('Valid trajectories: %d\n', height(validResults));

fprintf('Calibration / simulation failures: %d\n', ...
    sum(Status ~= "evaluated"));

end
