function message = test_wind_dynamics(cfg, launch_time)
%TEST_WIND_DYNAMICS Validate wind's contribution to projectile_ode_3d.
%
% Checks:
%   1. With k = 0, nonzero wind has no effect on the acceleration.
%   2. A constant tailwind produces the acceleration predicted by the
%      relative-velocity drag equation.
%   3. A constant headwind produces the predicted larger drag magnitude.
%   4. A constant crosswind produces the expected lateral acceleration.
%
% Drag model:
%   a_drag = -k * norm(v - w) * (v - w)

    if ~isfield(cfg, 'g') || ~isscalar(cfg.g) || ...
            ~isfinite(cfg.g) || cfg.g <= 0
        error('cfg.g must be a positive finite scalar.');
    end

    if ~isdatetime(launch_time) || ~isscalar(launch_time) || isnat(launch_time)
        error('launch_time must be a valid scalar datetime.');
    end

    gravity = cfg.g;
    drag_coefficient = 0.01;
    tolerance = 1e-10; % m/s^2

    %% Common projectile state and query time

    query_time_seconds = 1;
    state = [0; 80; 0; 10; 0; 0];
    velocity = state(4:6);

    %% Test 1: Zero drag must eliminate all wind effects

    nonzero_wind = [4; 0; -3];
    wind_data = make_constant_wind_data(launch_time, nonzero_wind);

    cfg_test = struct('g', gravity, 'k', 0, 'use_wind', true);

    actual = projectile_ode_3d( ...
        query_time_seconds, state, cfg_test, wind_data, launch_time);

    expected = [velocity; 0; -gravity; 0];
    zero_drag_error = max(abs(actual(:) - expected));

    if zero_drag_error > tolerance
        error(['Zero-drag test failed: wind affected the trajectory ', ...
            'despite k = 0 (maximum error %.3e).'], zero_drag_error);
    end

    %% Test 2: Tailwind

    tailwind = [5; 0; 0];
    tailwind_error = check_constant_wind_case( ...
        state, velocity, tailwind, drag_coefficient, gravity, ...
        query_time_seconds, launch_time, tolerance);

    %% Test 3: Headwind

    headwind = [-5; 0; 0];
    headwind_error = check_constant_wind_case( ...
        state, velocity, headwind, drag_coefficient, gravity, ...
        query_time_seconds, launch_time, tolerance);

    %% Test 4: Crosswind

    crosswind = [0; 0; 5];
    crosswind_error = check_constant_wind_case( ...
        state, velocity, crosswind, drag_coefficient, gravity, ...
        query_time_seconds, launch_time, tolerance);

    % A wind toward +z should induce acceleration toward +z for this state.
    crosswind_data = make_constant_wind_data(launch_time, crosswind);
    cfg_test.k = drag_coefficient;

    crosswind_derivative = projectile_ode_3d( ...
        query_time_seconds, state, cfg_test, crosswind_data, launch_time);

    if crosswind_derivative(6) <= 0
        error('Crosswind test failed: expected positive z acceleration.');
    end

    %% Check that headwind drag is stronger than tailwind drag

    tailwind_relative_velocity = velocity - tailwind;
    headwind_relative_velocity = velocity - headwind;

    tailwind_drag_magnitude = drag_coefficient * ...
        norm(tailwind_relative_velocity)^2;
    headwind_drag_magnitude = drag_coefficient * ...
        norm(headwind_relative_velocity)^2;

    if headwind_drag_magnitude <= tailwind_drag_magnitude
        error('Headwind test setup does not produce stronger drag than tailwind.');
    end

    %% Report

    maximum_error = max([zero_drag_error, tailwind_error, ...
        headwind_error, crosswind_error]);

    message = sprintf([ ...
        'Zero-drag, tailwind, headwind, and crosswind cases agree with ', ...
        'the relative-velocity drag equation; maximum acceleration ', ...
        'error %.3e m/s^2.'], maximum_error);

end

function error_value = check_constant_wind_case( ...
    state, velocity, wind_vector, k, gravity, query_time_seconds, ...
    launch_time, tolerance)
% Compare projectile_ode_3d against the analytical instantaneous derivative.

    wind_data = make_constant_wind_data(launch_time, wind_vector);
    cfg_test = struct('g', gravity, 'k', k, 'use_wind', true);

    actual = projectile_ode_3d( ...
        query_time_seconds, state, cfg_test, wind_data, launch_time);

    relative_velocity = velocity - wind_vector;
    drag_acceleration = -k * norm(relative_velocity) * relative_velocity;
    expected_acceleration = drag_acceleration + [0; -gravity; 0];
    expected = [velocity; expected_acceleration];

    error_value = max(abs(actual(:) - expected(:)));

    if error_value > tolerance
        error(['Wind-dynamics case failed for wind vector [%.3f %.3f %.3f]: ', ...
            'maximum derivative error %.3e (tolerance %.3e).'], ...
            wind_vector(1), wind_vector(2), wind_vector(3), ...
            error_value, tolerance);
    end

end

function wind_data = make_constant_wind_data(launch_time, wind_vector)
% Construct a constant wind field in the table format expected by
% interpolate_wind.

    heights = [10, 80, 120, 180];

    wind_data = table( ...
        launch_time + seconds([-10; 0; 10]), ...
        'VariableNames', {'time'});

    for h = heights

        wind_data.(sprintf('x_%dm', h)) = ...
            repmat(wind_vector(1), 3, 1);

        wind_data.(sprintf('y_%dm', h)) = ...
            repmat(wind_vector(2), 3, 1);

        wind_data.(sprintf('z_%dm', h)) = ...
            repmat(wind_vector(3), 3, 1);

    end

end
