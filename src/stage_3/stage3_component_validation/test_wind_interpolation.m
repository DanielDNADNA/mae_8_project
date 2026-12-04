function message = test_wind_interpolation(processed_wind_data)
%TEST_WIND_INTERPOLATION Validate interpolate_wind.
%
% Checks:
%   1. Interpolation at every supplied time/altitude data node reproduces
%      the processed Cartesian wind components.
%   2. Interpolation of a synthetic field that is linear in time and
%      altitude reproduces the exact value at an interior query point.

    heights = [10, 80, 120, 180];

    node_tolerance = 1e-8;   % m/s
    linear_tolerance = 1e-8; % m/s

    %% 1. Validate processed data

    if ~istable(processed_wind_data) || ...
            ~ismember('time', processed_wind_data.Properties.VariableNames) || ...
            ~isdatetime(processed_wind_data.time)

        error('processed_wind_data must be a table with datetime timestamps.');

    end

    times = processed_wind_data.time(:);

    if numel(times) < 2 || any(isnat(times))
        error('At least two valid wind timestamps are required.');
    end

    %% 2. Recover every supplied grid-node value

    max_node_error = 0;
    n_nodes = 0;

    for i = 1:numel(times)

        for h = heights

            x_name = sprintf('x_%dm', h);
            y_name = sprintf('y_%dm', h);
            z_name = sprintf('z_%dm', h);

            required_columns = {x_name, y_name, z_name};

            if ~all(ismember(required_columns, ...
                    processed_wind_data.Properties.VariableNames))

                error('Missing processed wind components at %d m.', h);

            end

            x_values = processed_wind_data.(x_name);
            y_values = processed_wind_data.(y_name);
            z_values = processed_wind_data.(z_name);

            expected = [ ...
                x_values(i); ...
                y_values(i); ...
                z_values(i)];

            actual = interpolate_wind(times(i), h, processed_wind_data);
            actual = actual(:);

            if numel(actual) ~= 3 || any(~isfinite(actual))
                error('Invalid interpolated vector at node %d, %d m.', i, h);
            end

            node_error = max(abs(actual - expected));

            max_node_error = max(max_node_error, node_error);
            n_nodes = n_nodes + 1;

        end

    end

    if max_node_error > node_tolerance

        error(['Wind interpolation does not reproduce input nodes: ', ...
            'maximum error %.3e m/s (tolerance %.3e m/s).'], ...
            max_node_error, node_tolerance);

    end

    %% 3. Construct a synthetic linear wind field

    t0 = times(1);

    tau_hours = [0; 1; 2];

    synthetic = table( ...
        t0 + hours(tau_hours), ...
        'VariableNames', {'time'});

    % Eastward wind component:
    % wx(t,h) = 1.25 + 0.40*t + 0.010*h

    x_intercept = 1.25;
    x_time_slope = 0.40;
    x_height_slope = 0.010;

    % Northward wind component:
    % wz(t,h) = -2.00 - 0.15*t + 0.004*h

    z_intercept = -2.00;
    z_time_slope = -0.15;
    z_height_slope = 0.004;

    for h = heights

        synthetic.(sprintf('x_%dm', h)) = ...
            x_intercept + ...
            x_time_slope .* tau_hours + ...
            x_height_slope .* h;

        synthetic.(sprintf('y_%dm', h)) = zeros(3, 1);

        synthetic.(sprintf('z_%dm', h)) = ...
            z_intercept + ...
            z_time_slope .* tau_hours + ...
            z_height_slope .* h;

    end

    %% 4. Query the synthetic field at an interior point

    query_tau_hours = 0.5;
    query_time = t0 + hours(query_tau_hours);

    query_altitude = 95;

    % Analytical expected wind vector at this location.
    expected_linear = [
        x_intercept + ...
            x_time_slope * query_tau_hours + ...
            x_height_slope * query_altitude;

        0;

        z_intercept + ...
            z_time_slope * query_tau_hours + ...
            z_height_slope * query_altitude
    ];

    % Obtain the interpolated wind vector.
    actual_linear = interpolate_wind( ...
        query_time, query_altitude, synthetic);

    actual_linear = actual_linear(:);

    if numel(actual_linear) ~= 3 || any(~isfinite(actual_linear))
        error('Invalid interpolation result for the synthetic field.');
    end

    %% 5. Compare against analytical result

    linear_error = max(abs(actual_linear - expected_linear));

    if linear_error > linear_tolerance

        error(['Synthetic linear-field interpolation error %.3e m/s ', ...
            'exceeds tolerance %.3e m/s.'], ...
            linear_error, linear_tolerance);

    end

    %% 6. Report results

    message = sprintf([ ...
        '%d data nodes checked; maximum node error %.3e m/s; ', ...
        'synthetic linear-field error %.3e m/s.'], ...
        n_nodes, max_node_error, linear_error);

end