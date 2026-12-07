function [ensemble, diagnostics] = runStage5ScenarioCEnsemble(cfg, scenario)
%RUNSTAGE5SCENARIOCENSEMBLE
% Generate an ensemble of independent Scenario C puck-system simulations.
%
% Realization 1 is the existing baseline scenario.puckHistory.
% Additional realizations use independent random initial configurations.
%
% No projectile trajectories or projectile launch parameters are randomized.
%
% Outputs:
%   ensemble:
%       Aggregated occupancy statistics
%       sampledPuckPositions: time x puck x coordinate x realization
%       stateSampleTimes
%       realizationSeeds
%       numRealizations
%
%   diagnostics:
%       Per-realization simulation and occupancy diagnostics

%% 1. Validate inputs

if nargin < 2
    error('Both cfg and scenario are required.');
end

if ~isfield(cfg, 'stage5') || ~isfield(cfg.stage5, 'scenarioC')
    error('Missing cfg.stage5.scenarioC configuration.');
end

c = cfg.stage5.scenarioC;

requiredConfigFields = { ...
    'numEnsembleRealizations', ...
    'ensembleSeed', ...
    'occupancyTimeSampleStep', ...
    'occupancyGridStep', ...
    'occupancyTimeBinWidth', ...
    'randomSeed', ...
    'simulationTimeStep', ...
    'recordTimeStep'};

for k = 1:numel(requiredConfigFields)
    if ~isfield(c, requiredConfigFields{k})
        error('Missing Scenario C configuration field: %s', ...
            requiredConfigFields{k});
    end
end

requiredScenarioFields = { ...
    'puckHistory', ...
    'arenaRadius', ...
    'puckRadius', ...
    'projectileRadius', ...
    'fireTimeRange', ...
    'projectileTspan', ...
    'gravityAlongSlope'};

for k = 1:numel(requiredScenarioFields)
    if ~isfield(scenario, requiredScenarioFields{k})
        error('Missing scenario field: %s', ...
            requiredScenarioFields{k});
    end
end

numRealizations = c.numEnsembleRealizations;

if numRealizations < 2 || numRealizations ~= floor(numRealizations)
    error('numEnsembleRealizations must be an integer >= 2.');
end

%% 2. Define arrival-time and sampling intervals

arrivalTimeRange = [ ...
    scenario.fireTimeRange(1), ...
    scenario.fireTimeRange(2) + scenario.projectileTspan(2)];

sampleTimes = (arrivalTimeRange(1):c.occupancyTimeSampleStep: ...
    arrivalTimeRange(2)).';

if isempty(sampleTimes)
    error('The occupancy sampling interval is empty.');
end

%% 3. Prepare realization seeds

% The existing scenario is realization 1.
realizationSeeds = zeros(numRealizations, 1);
realizationSeeds(1) = c.randomSeed;

% Generate additional unique seeds.
nextSeed = c.ensembleSeed;

for k = 2:numRealizations

    while any(realizationSeeds(1:k-1) == nextSeed)
        nextSeed = nextSeed + 1;
    end

    realizationSeeds(k) = nextSeed;
    nextSeed = nextSeed + 1;
end

%% 4. Initialize output storage

baselineHistory = scenario.puckHistory;

if ~isfield(baselineHistory, 't') || ...
        ~isfield(baselineHistory, 'X') || ...
        ~isfield(baselineHistory, 'Y')
    error('Baseline puck history must contain t, X, and Y.');
end

numPucks = size(baselineHistory.X, 2);

if size(baselineHistory.Y, 2) ~= numPucks
    error('Baseline X and Y histories have inconsistent puck counts.');
end

if size(baselineHistory.X, 1) ~= numel(baselineHistory.t) || ...
        size(baselineHistory.Y, 1) ~= numel(baselineHistory.t)
    error('Baseline history dimensions do not match its time vector.');
end

if baselineHistory.t(end) < sampleTimes(end)
    error('Baseline simulation does not cover the requested arrival-time range.');
end

sampledPuckPositions = zeros( ...
    numel(sampleTimes), numPucks, 2, numRealizations);

occupancyProbabilitySum = [];
occupancyCountsSum = [];
sampleCountsSum = [];

occupancyTemplate = [];
realizationDiagnostics = cell(numRealizations, 1);

%% 5. Run each realization

fprintf('\n========================================\n');
fprintf('SCENARIO C PUCK-SYSTEM ENSEMBLE\n');
fprintf('========================================\n');

fprintf('Realizations: %d\n', numRealizations);
fprintf('Pucks per realization: %d\n', numPucks);
fprintf('Arrival-time interval: %.2f to %.2f s\n', ...
    arrivalTimeRange(1), arrivalTimeRange(2));

for realization = 1:numRealizations

    fprintf('\nRealization %d/%d\n', ...
        realization, numRealizations);

    %% 5.1 Obtain puck history

    if realization == 1

        % Reuse the already-computed baseline simulation.
        S = baselineHistory;

        fprintf('Using existing baseline simulation.\n');

    else

        % Copy the configuration and change only the random seed.
        cfgRun = cfg;

        cfgRun.stage5.scenarioC.randomSeed = ...
            realizationSeeds(realization);

        % Keep the duration consistent with the baseline history.
        cfgRun.stage5.scenarioC.simulationDuration = ...
            baselineHistory.t(end);

        fprintf('Random seed: %d\n', ...
            realizationSeeds(realization));

        S = simulateStage5ScenarioC(cfgRun);

    end

    %% 5.2 Validate this realization

    if size(S.X, 2) ~= numPucks || ...
            size(S.Y, 2) ~= numPucks
        error('Realization %d has an inconsistent puck count.', ...
            realization);
    end

    if S.t(end) < sampleTimes(end)
        error('Realization %d does not cover the requested time range.', ...
            realization);
    end

    %% 5.3 Store sampled puck positions

    % The occupancy evaluator uses podium-local planar coordinates.
    % S.X and S.Y are the simulator's local planar coordinates.

    sampledPuckPositions(:, :, 1, realization) = ...
        interp1(S.t(:), S.X, sampleTimes, 'linear');

    sampledPuckPositions(:, :, 2, realization) = ...
        interp1(S.t(:), S.Y, sampleTimes, 'linear');

    %% 5.4 Calculate occupancy for this realization

    occupancy = estimatePuckOccupancy( ...
        S, ...
        scenario.arenaRadius, ...
        scenario.puckRadius, ...
        scenario.projectileRadius, ...
        arrivalTimeRange, ...
        c.occupancyTimeSampleStep, ...
        c.occupancyGridStep, ...
        c.occupancyTimeBinWidth, ...
        scenario.gravityAlongSlope);

    if realization == 1

        occupancyTemplate = occupancy;

        if ~isfield(occupancy, 'probabilityByTimeBin')
            error(['estimatePuckOccupancy must return ', ...
                'probabilityByTimeBin.']);
        end

        occupancyProbabilitySum = ...
            zeros(size(occupancy.probabilityByTimeBin));

    else

        if ~isequal(size(occupancy.probabilityByTimeBin), ...
                size(occupancyProbabilitySum))
            error('Occupancy dimensions differ between realizations.');
        end

    end

    %% 5.5 Accumulate occupancy statistics

    occupancyProbabilitySum = occupancyProbabilitySum + ...
        occupancy.probabilityByTimeBin;

    if isfield(occupancy, 'occupancyCounts')

        if isempty(occupancyCountsSum)
            occupancyCountsSum = double(occupancy.occupancyCounts);
        else
            if ~isequal(size(occupancyCountsSum), ...
                    size(occupancy.occupancyCounts))
                error('Occupancy count dimensions differ.');
            end

            occupancyCountsSum = occupancyCountsSum + ...
                double(occupancy.occupancyCounts);
        end

    end

    if isfield(occupancy, 'sampleCounts')

        if isempty(sampleCountsSum)
            sampleCountsSum = double(occupancy.sampleCounts);
        else
            if ~isequal(size(sampleCountsSum), ...
                    size(occupancy.sampleCounts))
                error('Sample count dimensions differ.');
            end

            sampleCountsSum = sampleCountsSum + ...
                double(occupancy.sampleCounts);
        end

    end

    %% 5.6 Store diagnostics

    realizationDiagnostics{realization} = struct( ...
        'seed', realizationSeeds(realization), ...
        'occupancyMaximum', occupancy.maxOverallProbability, ...
        'simulationEndTime', S.t(end));

    fprintf('Maximum occupancy: %.4f\n', ...
        occupancy.maxOverallProbability);

end

%% 6. Construct aggregated ensemble occupancy

ensemble = occupancyTemplate;

% Average the per-realization occupancy probabilities.
ensemble.probabilityByTimeBin = ...
    occupancyProbabilitySum ./ numRealizations;

% Preserve accumulated counts when available.
if ~isempty(occupancyCountsSum)
    ensemble.occupancyCounts = occupancyCountsSum;
end

if ~isempty(sampleCountsSum)
    ensemble.sampleCounts = sampleCountsSum;
end

ensemble.maxOverallProbability = ...
    max(ensemble.probabilityByTimeBin(:));

ensemble.numRealizations = numRealizations;
ensemble.realizationSeeds = realizationSeeds;
ensemble.stateSampleTimes = sampleTimes;
ensemble.sampledPuckPositions = sampledPuckPositions;
ensemble.arrivalTimeRange = arrivalTimeRange;

%% 7. Construct diagnostics

diagnostics = struct();

diagnostics.numRealizations = numRealizations;
diagnostics.realizationSeeds = realizationSeeds;
diagnostics.realizations = realizationDiagnostics;
diagnostics.arrivalTimeRange = arrivalTimeRange;
diagnostics.maxOverallProbability = ...
    ensemble.maxOverallProbability;

%% 8. Display summary

fprintf('\n========================================\n');
fprintf('ENSEMBLE COMPLETE\n');
fprintf('========================================\n');

fprintf('Realizations: %d\n', numRealizations);
fprintf('Maximum aggregated occupancy: %.4f\n', ...
    ensemble.maxOverallProbability);

fprintf('Sampled time points: %d\n', numel(sampleTimes));

fprintf('Seed range: %d to %d\n', ...
    min(realizationSeeds), max(realizationSeeds));

end
