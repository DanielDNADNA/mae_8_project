% checks: speed is constant (elastic collsions)
% if collisions occur when the when the center reaches the effective radius
% i.e. radius of arena - puck radius
% checks if the normal component of velocity is reversed
% while the tangential component is preserved
% checks if time is increasing
% checks if moving in a straight line
% checks if puck never eaves effective area. 

function results = stage_4a_validation()
% Validate the Scenario A circular-arena puck simulation.
%
% Uses the project configuration and Stage 5 copies of:
%   puck.m
%   puckPositionAtTime.m
%
% Returns a table containing validation results.

%% 1. Project setup

validation_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(validation_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));

if ~isfolder(project_root)
    error('Project root not found.');
end

cfg = config_project();

%% 2. Read configuration

required_fields = {
    'arena_rad'
    'puck_rad'
    'puck_initial_pos'
    'puck_v0'
    'puck_deg0'
    'puck_bounce_max'
};

for k = 1:numel(required_fields)
    if ~isfield(cfg, required_fields{k})
        error('Missing configuration field: cfg.%s', ...
            required_fields{k});
    end
end

arenaRadius = cfg.arena_rad;
puckRadius = cfg.puck_rad;
p0 = cfg.puck_initial_pos(:).';
v0 = cfg.puck_v0;
theta0 = cfg.puck_deg0;
bouncemax = cfg.puck_bounce_max;

effectiveRadius = arenaRadius - puckRadius;

if effectiveRadius <= 0
    error('Puck radius must be smaller than arena radius.');
end

if norm(p0) >= effectiveRadius
    error('Initial puck position is outside the allowed region.');
end

v0vec = v0 * [cosd(theta0), sind(theta0)];

%% 3. Generate puck trajectory

[puckPos, puckVel, puckTime] = puck( ...
    arenaRadius, puckRadius, p0, v0vec, bouncemax);

fprintf('\nScenario A puck simulation generated.\n');
fprintf('Wall collisions: %d\n', size(puckPos, 1) - 1);
fprintf('Available simulation time: %.4f s\n', puckTime(end));

%% 4. Validation tests

% Numerical tolerances
positionTol = 1e-10 * max(1, arenaRadius);
velocityTol = 1e-10 * max(1, v0);

%% Test 1: Speed conservation

speeds = sqrt(sum(puckVel.^2, 2));

speedError = max(abs(speeds - v0));

%% Test 2: Collision positions lie on the effective boundary

collisionRadii = sqrt(sum(puckPos(2:end,:).^2, 2));

radiusError = max(abs(collisionRadii - effectiveRadius));

%% Test 3: Specular reflection law

nCollisions = size(puckPos, 1) - 1;
reflectionErrors = zeros(nCollisions, 1);

for k = 1:nCollisions

    normal = puckPos(k+1,:) / effectiveRadius;

    velocityBefore = puckVel(k,:);
    velocityAfter = puckVel(k+1,:);

    expectedVelocity = velocityBefore - ...
        2 * dot(velocityBefore, normal) * normal;

    reflectionErrors(k) = norm( ...
        velocityAfter - expectedVelocity);

end

reflectionError = max(reflectionErrors);

%% Test 4: Collision timestamps are strictly increasing

timeSteps = diff(puckTime);
minTimeStep = min(timeSteps);

timeMonotonic = all(timeSteps > 0);

%% Test 5: Position interpolation

% Evaluate the puck at the midpoint of every straight segment.
midTimes = (puckTime(1:end-1) + puckTime(2:end)) / 2;

interpolatedPositions = puckPositionAtTime( ...
    puckPos, puckVel, puckTime, midTimes);

% Analytical position at each midpoint.
midElapsed = midTimes - puckTime(1:end-1);

expectedPositions = puckPos(1:end-1,:) + ...
    bsxfun(@times, puckVel(1:end-1,:), midElapsed);

interpolationErrors = sqrt(sum( ...
    (interpolatedPositions - expectedPositions).^2, 2));

interpolationError = max(interpolationErrors);

%% Test 6: Puck remains inside the allowed region

positionRadii = sqrt(sum(puckPos.^2, 2));
interpolatedRadii = sqrt(sum(interpolatedPositions.^2, 2));

maxPathRadius = max([positionRadii; interpolatedRadii]);

boundaryViolation = max(0, maxPathRadius - effectiveRadius);

%% 5. Compile results

testNames = [
    "Speed conservation"
    "Collision radius"
    "Reflection law"
    "Time monotonicity"
    "Position interpolation"
    "Path boundary"
];

measured = [
    speedError
    radiusError
    reflectionError
    minTimeStep
    interpolationError
    boundaryViolation
];

tolerances = [
    velocityTol
    positionTol
    velocityTol
    0
    positionTol
    positionTol
];

units = [
    "m/s"
    "m"
    "m/s"
    "s"
    "m"
    "m"
];

passed = [
    speedError <= velocityTol
    radiusError <= positionTol
    reflectionError <= velocityTol
    timeMonotonic
    interpolationError <= positionTol
    boundaryViolation <= positionTol
];

results = table( ...
    testNames, measured, tolerances, units, passed, ...
    'VariableNames', ...
    {'Test', 'MeasuredError', 'Tolerance', 'Units', 'Passed'});

%% 6. Display results

fprintf('\n========================================\n');
fprintf('Stage 4A Validation Results\n');
fprintf('========================================\n\n');

disp(results);

fprintf('Speed range: %.12f to %.12f m/s\n', ...
    min(speeds), max(speeds));

fprintf('Speed variation: %.6e %%\n', ...
    100 * (max(speeds) - min(speeds)) / mean(speeds));

fprintf('\n');

if all(passed)
    fprintf('All %d validation tests passed.\n', numel(passed));
else
    warning('%d of %d validation tests failed.', ...
        sum(~passed), numel(passed));
end

%% 7. Plot trajectory

plotPuckTrajectory( ...
    puckPos, puckVel, arenaRadius, puckRadius);

end