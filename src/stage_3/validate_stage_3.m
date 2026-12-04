
function validation_results = validate_stage_3( ...
    cfg, target_x, target_y, tspan, data_path, launch_time)
%VALIDATE_STAGE_3 Compare Stage 3 inverse solutions against Stages 1 and 2.
%
% Stage 1 reference:
%   Analytical projectile equations with zero drag.
%
% Stage 2 reference:
%   Launch angles obtained from launch_angle_drag.
%
% Stage 3:
%   Independently finds the launch elevation, azimuth, and flight time
%   using find_launch_angles_3d.
%
% Inputs:
%   cfg         - Project configuration
%   target_x    - Target x-coordinate (m)
%   target_y    - Target y-coordinate (m)
%   tspan       - Stage 2 reference integration interval (s)
%   data_path   - Directory for exported validation results
%   launch_time - Datetime corresponding to t = 0
%
% Output:
%   validation_results - Table comparing reference and Stage 3 solutions

    %% 1. Validate inputs

    if ~isstruct(cfg)
        error('cfg must be a structure.');
    end

    required_fields = {'v0', 'g', 'k'};

    for i = 1:numel(required_fields)
        if ~isfield(cfg, required_fields{i})
            error('Missing configuration field: cfg.%s', ...
                required_fields{i});
        end
    end

    if ~isscalar(target_x) || ~isfinite(target_x) || target_x <= 0
        error('target_x must be a positive finite scalar.');
    end

    if ~isscalar(target_y) || ~isfinite(target_y)
        error('target_y must be a finite scalar.');
    end

    if numel(tspan) ~= 2 || tspan(1) ~= 0 || ...
            ~all(isfinite(tspan)) || tspan(2) <= 0
        error('tspan must be [0, positive_end_time].');
    end

    if cfg.v0 <= 0 || cfg.g <= 0 || cfg.k <= 0
        error('Expected positive launch speed, gravity, and drag coefficient.');
    end

    if ~isdatetime(launch_time) || ~isscalar(launch_time) || ...
            isnat(launch_time)
        error('launch_time must be a valid scalar datetime.');
    end

    if ~isfolder(data_path)
        mkdir(data_path);
    end

    %% 2. Configure common target

    % The validation target lies in the x-y plane.
    cfg.x = target_x;
    cfg.y = target_y;
    cfg.z = 0;

    % Wind is disabled for both comparisons.
    cfg.use_wind = false;

    % Stage 3 searches for the target using its three-dimensional model.
    azimuth_reference = 0;

    %% 3. Calculate Stage 1 analytical reference angles

    fprintf('\n========================================\n');
    fprintf('Stage 1: Analytical reference\n');
    fprintf('========================================\n');

    % Ballistic equation discriminant.
    discriminant = cfg.v0^4 - ...
        cfg.g * (cfg.g * target_x^2 + 2 * target_y * cfg.v0^2);

    if discriminant < 0
        error('The target is unreachable under the Stage 1 model.');
    end

    % Analytical low- and high-angle solutions.
    theta_stage1 = atand([ ...
        (cfg.v0^2 - sqrt(discriminant)) / (cfg.g * target_x), ...
        (cfg.v0^2 + sqrt(discriminant)) / (cfg.g * target_x)]);

    theta_stage1 = sort(theta_stage1(:));

    % Analytical flight times.
    flight_time_stage1 = target_x ./ ...
        (cfg.v0 .* cosd(theta_stage1));

    fprintf('Analytical Stage 1 angles:\n');
    fprintf('  Low:  %.10f degrees\n', theta_stage1(1));
    fprintf('  High: %.10f degrees\n', theta_stage1(2));

    %% 4. Run Stage 3 against Stage 1

    cfg_stage1 = cfg;
    cfg_stage1.k = 0;
    cfg_stage1.use_wind = false;

    initial_guesses_stage1 = [ ...
        theta_stage1, ...
        repmat(azimuth_reference, 2, 1), ...
        flight_time_stage1];

    stage1_output_path = fullfile(data_path, ...
        'validation_stage_1');

    [stage1_solutions, ~] = find_launch_angles_3d( ...
        initial_guesses_stage1, cfg_stage1, [], ...
        launch_time, stage1_output_path);

    % Keep accepted solutions and sort by elevation.
    stage1_solutions = stage1_solutions( ...
        stage1_solutions.accepted, :);

    stage1_solutions = sortrows(stage1_solutions, 'theta_deg');

    if height(stage1_solutions) ~= 2
        error('Stage 3 did not recover two distinct Stage 1 solutions.');
    end

    %% 5. Obtain Stage 2 reference angles

    fprintf('\n========================================\n');
    fprintf('Stage 2: Drag-based reference\n');
    fprintf('========================================\n');

    cfg_stage2 = cfg;
    cfg_stage2.use_wind = false;

    % Stage 2 launch_angle_drag returns angles in radians.
    theta_stage2_rad = launch_angle_drag(cfg_stage2);

    theta_stage2_rad = theta_stage2_rad(:);

    theta_stage2_rad = theta_stage2_rad( ...
        isfinite(theta_stage2_rad));

    if numel(theta_stage2_rad) ~= 2
        error(['Expected two Stage 2 reference angles, but received %d. ', ...
            'Check the Stage 2 root finder.'], ...
            numel(theta_stage2_rad));
    end

    theta_stage2 = sort(rad2deg(theta_stage2_rad));

    fprintf('Stage 2 reference angles:\n');
    fprintf('  Low:  %.10f degrees\n', theta_stage2(1));
    fprintf('  High: %.10f degrees\n', theta_stage2(2));

    %% 6. Calculate Stage 2 reference flight times

    % Find when each Stage 2 trajectory crosses x = target_x.
    % This is independent of the Stage 3 target-error calculation.

    flight_time_stage2 = zeros(2, 1);

    for i = 1:2

        flight_time_stage2(i) = stage2_target_crossing_time( ...
            theta_stage2(i), cfg_stage2, target_x, tspan);

    end

    %% 7. Run Stage 3 against Stage 2

    initial_guesses_stage2 = [ ...
        theta_stage2, ...
        repmat(azimuth_reference, 2, 1), ...
        flight_time_stage2];

    stage2_output_path = fullfile(data_path, ...
        'validation_stage_2');

    [stage2_solutions, ~] = find_launch_angles_3d( ...
        initial_guesses_stage2, cfg_stage2, [], ...
        launch_time, stage2_output_path);

    stage2_solutions = stage2_solutions( ...
        stage2_solutions.accepted, :);

    stage2_solutions = sortrows(stage2_solutions, 'theta_deg');

    if height(stage2_solutions) ~= 2
        error('Stage 3 did not recover two distinct Stage 2 solutions.');
    end

    %% 8. Compare reference and Stage 3 solutions

    reference_stage = [
        repmat("Stage 1 (no drag)", 2, 1);
        repmat("Stage 2 (drag)", 2, 1)
    ];

    root_index = [1; 2; 1; 2];

    reference_theta = [
        theta_stage1;
        theta_stage2
    ];

    reference_azimuth = zeros(4, 1);

    reference_flight_time = [
        flight_time_stage1;
        flight_time_stage2
    ];

    stage3_theta = [
        stage1_solutions.theta_deg;
        stage2_solutions.theta_deg
    ];

    stage3_azimuth = [
        stage1_solutions.azimuth_deg;
        stage2_solutions.azimuth_deg
    ];

    stage3_flight_time = [
        stage1_solutions.flight_time;
        stage2_solutions.flight_time
    ];

    stage3_error_norm = [
        stage1_solutions.error_norm;
        stage2_solutions.error_norm
    ];

    stage3_exitflag = [
        stage1_solutions.exitflag;
        stage2_solutions.exitflag
    ];

    % Signed differences.
    theta_difference = stage3_theta - reference_theta;

    % Circular azimuth difference, normalized to [-180, 180).
    azimuth_difference = mod( ...
        stage3_azimuth - reference_azimuth + 180, 360) - 180;

    flight_time_difference = ...
        stage3_flight_time - reference_flight_time;

    %% 9. Evaluate validation tolerances

    theta_tolerance_deg = 1e-3;
    azimuth_tolerance_deg = 1e-3;
    flight_time_tolerance = 1e-3;
    position_tolerance_m = 1e-3;

    angle_match = ...
        abs(theta_difference) <= theta_tolerance_deg & ...
        abs(azimuth_difference) <= azimuth_tolerance_deg;

    flight_time_match = ...
        abs(flight_time_difference) <= flight_time_tolerance;

    position_match = ...
        stage3_error_norm <= position_tolerance_m;

    passed = angle_match & flight_time_match & position_match;

    %% 10. Construct comparison table

    validation_results = table( ...
        reference_stage, root_index, ...
        reference_theta, stage3_theta, theta_difference, ...
        reference_azimuth, stage3_azimuth, azimuth_difference, ...
        reference_flight_time, stage3_flight_time, ...
        flight_time_difference, stage3_error_norm, ...
        stage3_exitflag, passed, ...
        'VariableNames', { ...
        'reference_stage', 'root_index', ...
        'reference_theta_deg', 'stage3_theta_deg', ...
        'theta_difference_deg', ...
        'reference_azimuth_deg', 'stage3_azimuth_deg', ...
        'azimuth_difference_deg', ...
        'reference_flight_time_s', 'stage3_flight_time_s', ...
        'flight_time_difference_s', ...
        'stage3_position_error_m', 'stage3_exitflag', 'passed'});

    %% 11. Export validation results

    results_path = fullfile(data_path, ...
        'stage_3_angle_validation.csv');

    writetable(validation_results, results_path);

    %% 12. Report validation results

    fprintf('\n========================================\n');
    fprintf('Stage 3 Angle Validation Summary\n');
    fprintf('========================================\n');

    disp(validation_results);

    fprintf('Angle tolerance:      %.2e degrees\n', theta_tolerance_deg);
    fprintf('Azimuth tolerance:    %.2e degrees\n', azimuth_tolerance_deg);
    fprintf('Flight-time tolerance: %.2e seconds\n', flight_time_tolerance);
    fprintf('Position tolerance:   %.2e meters\n', position_tolerance_m);

    fprintf('\nPassed comparisons: %d of %d\n', ...
        sum(passed), numel(passed));

    fprintf('Results exported to:\n%s\n', results_path);

    if ~all(passed)
        warning(['One or more Stage 3 solutions did not agree with ', ...
            'their reference solutions within the selected tolerances.']);
    end

end


%% Local helper: Stage 2 target-crossing time

function flight_time = stage2_target_crossing_time( ...
    theta_deg, cfg, target_x, tspan)
%STAGE2_TARGET_CROSSING_TIME Find the time at which the Stage 2
%trajectory first crosses the target x-coordinate.

    theta_rad = deg2rad(theta_deg);

    initial_state = [
        0;
        0;
        cfg.v0 * cos(theta_rad);
        cfg.v0 * sin(theta_rad)
    ];

    ode_function = @(time, state) projectile_ode( ...
        time, state, cfg.g, cfg.k);

    options = odeset('Events', ...
        @(time, state) target_plane_event(time, state, target_x));

    [~, ~, te, ye, ie] = ode45( ...
        ode_function, tspan, initial_state, options);

    if isempty(te) || isempty(ie)
        error(['Stage 2 trajectory at %.8f degrees did not cross ', ...
            'the target x-coordinate within tspan.'], theta_deg);
    end

    if ye(1, 2) < 0
        error(['Stage 2 trajectory at %.8f degrees crossed the ', ...
            'target x-coordinate after passing below ground.'], theta_deg);
    end

    flight_time = te(1);

end


%% Local helper: Target x-plane event

function [value, isterminal, direction] = target_plane_event( ...
    ~, state, target_x)

    value = state(1) - target_x;

    isterminal = 1;

    direction = sign(target_x);

end
