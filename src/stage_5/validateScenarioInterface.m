
function validateScenarioInterface(scenario)
%VALIDATESCENARIOINTERFACE
% Validate the common Stage 5 scenario data contract.
%
% This function checks structural and numerical validity only.
% It does not evaluate the scenario's state callback.

    %% 1. Validate input structure

    if ~isstruct(scenario) || ~isscalar(scenario)
        error('Scenario must be a scalar struct.');
    end

    requiredFields = { ...
        'name', ...
        'numPucks', ...
        'arenaRadius', ...
        'puckRadius', ...
        'projectileRadius', ...
        'arenaCenter', ...
        'surfacePoint', ...
        'surfaceNormal', ...
        'podiumBasis', ...
        'launcherPosition', ...
        'obstacles', ...
        'puckStateFcn', ...
        'fireTimeRange', ...
        'projectileTspan'};

    for k = 1:numel(requiredFields)

        field = requiredFields{k};

        if ~isfield(scenario,field)
            error('Scenario is missing required field: %s',field);
        end

    end

    %% 2. Validate scenario identification

    if ~(ischar(scenario.name) || ...
            (isstring(scenario.name) && isscalar(scenario.name)))

        error('scenario.name must be a character vector or scalar string.');

    end

    %% 3. Validate puck count and physical dimensions

    if ~isnumeric(scenario.numPucks) || ...
            ~isscalar(scenario.numPucks) || ...
            ~isfinite(scenario.numPucks) || ...
            scenario.numPucks < 1 || ...
            scenario.numPucks ~= floor(scenario.numPucks)

        error('scenario.numPucks must be a positive integer.');

    end

    positiveFields = { ...
        'arenaRadius', ...
        'puckRadius', ...
        'projectileRadius'};

    for k = 1:numel(positiveFields)

        field = positiveFields{k};
        value = scenario.(field);

        if ~isnumeric(value) || ...
                ~isscalar(value) || ...
                ~isreal(value) || ...
                ~isfinite(value) || ...
                value <= 0

            error('scenario.%s must be a positive finite scalar.',field);

        end

    end

    %% 4. Validate world-coordinate vectors

    vectorFields = { ...
        'arenaCenter', ...
        'surfacePoint', ...
        'surfaceNormal', ...
        'launcherPosition'};

    for k = 1:numel(vectorFields)

        field = vectorFields{k};
        value = scenario.(field);

        if ~isnumeric(value) || ...
                ~isreal(value) || ...
                ~isvector(value) || ...
                numel(value) ~= 3 || ...
                any(~isfinite(value(:)))

            error('scenario.%s must be a finite three-dimensional vector.', ...
                field);

        end

    end

    if norm(scenario.surfaceNormal) == 0
        error('scenario.surfaceNormal cannot be zero.');
    end

    %% 5. Validate podium basis

    B = scenario.podiumBasis;

    if ~isnumeric(B) || ...
            ~isreal(B) || ...
            ~isequal(size(B),[3,3]) || ...
            any(~isfinite(B(:))) || ...
            rank(B) < 3

        error('scenario.podiumBasis must be a finite, nonsingular 3-by-3 matrix.');

    end

    %% 6. Validate obstacle representation

    if ~isnumeric(scenario.obstacles) || ...
            ~isreal(scenario.obstacles) || ...
            ~ismatrix(scenario.obstacles) || ...
            any(~isfinite(scenario.obstacles(:)))

        error('scenario.obstacles must be a finite numeric matrix.');

    end

    %% 7. Validate state callback

    if ~isa(scenario.puckStateFcn,'function_handle')
        error('scenario.puckStateFcn must be a function handle.');
    end

    %% 8. Validate time intervals

    fireRange = scenario.fireTimeRange;

    if ~isnumeric(fireRange) || ...
            ~isreal(fireRange) || ...
            numel(fireRange) ~= 2 || ...
            any(~isfinite(fireRange(:))) || ...
            fireRange(2) <= fireRange(1)

        error('scenario.fireTimeRange must be a finite increasing interval.');

    end

    projectileTspan = scenario.projectileTspan;

    if ~isnumeric(projectileTspan) || ...
            ~isreal(projectileTspan) || ...
            numel(projectileTspan) ~= 2 || ...
            any(~isfinite(projectileTspan(:))) || ...
            projectileTspan(2) <= projectileTspan(1)

        error('scenario.projectileTspan must be a finite increasing interval.');

    end

end
