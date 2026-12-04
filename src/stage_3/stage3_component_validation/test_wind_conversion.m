function message = test_wind_conversion(raw_wind_data, processed_wind_data)
%TEST_WIND_CONVERSION Verify meteorological wind conversion to x/y/z.
%
% Coordinate convention:
%   x = East, y = Up, z = North
%
% Meteorological direction specifies where the wind comes FROM, measured
% clockwise from North. Therefore:
%   x = -speed * sind(direction)
%   y = 0
%   z = -speed * cosd(direction)
%
% The test compares process_wind_data output against the raw API values at
% all available timestamps and the four configured altitude levels.

    heights = [10, 80, 120, 180];
    tolerance = 1e-10;  % m/s

    %% Check required input fields

    raw_time = read_data_column(raw_wind_data, 'time');

    if ~istable(processed_wind_data) || ...
        ~ismember('time', processed_wind_data.Properties.VariableNames)
    error('Processed wind data must be a table containing time.');
    end

    processed_time = processed_wind_data.time;
    processed_variables = processed_wind_data.Properties.VariableNames;

    if ~isdatetime(raw_time) || ~isdatetime(processed_time)
        error('Raw and processed wind timestamps must be datetime arrays.');
    end

    %% Align raw and processed rows by timestamp

    [raw_time_sorted, raw_order] = sort(raw_time(:));
    [processed_time_sorted, processed_order] = sort(processed_time(:));

    if ~isequal(raw_time_sorted, processed_time_sorted)
        error(['Raw and processed wind timestamps do not match. ', ...
            'Check that process_wind_data preserves the observations.']);
    end

    max_component_error = 0;
    n_samples = numel(raw_time_sorted);

    %% Compare all Cartesian components at every altitude

    for h = heights

        speed_name = sprintf('wind_speed_%dm', h);
        direction_name = sprintf('wind_direction_%dm', h);
        x_name = sprintf('x_%dm', h);
        y_name = sprintf('y_%dm', h);
        z_name = sprintf('z_%dm', h);

        speed = read_data_column(raw_wind_data, speed_name);
        direction = read_data_column(raw_wind_data, direction_name);

        if ~all(ismember({x_name, y_name, z_name}, processed_variables))
            error('Processed wind data is missing one or more columns at %d m.', h);
        end

        speed = speed(raw_order);
        direction = direction(raw_order);

        expected_x = -speed .* sind(direction);
        expected_y = zeros(size(speed));
        expected_z = -speed .* cosd(direction);

        actual_x = processed_wind_data.(x_name);
        actual_y = processed_wind_data.(y_name);
        actual_z = processed_wind_data.(z_name);

        actual_x = actual_x(processed_order);
        actual_y = actual_y(processed_order);
        actual_z = actual_z(processed_order);

        if any(~isfinite([expected_x; expected_y; expected_z; ...
                actual_x(:); actual_y(:); actual_z(:)]))
            error('Non-finite wind components encountered at %d m.', h);
        end

        component_error = max([ ...
            abs(actual_x(:) - expected_x(:)); ...
            abs(actual_y(:) - expected_y(:)); ...
            abs(actual_z(:) - expected_z(:))]);

        max_component_error = max(max_component_error, component_error);

    end

    %% Check cardinal-direction sign convention

    cardinal_directions = [0; 90; 180; 270];
    cardinal_speed = ones(4, 1);

    cardinal_actual = [ ...
        -cardinal_speed .* sind(cardinal_directions), ...
        zeros(4, 1), ...
        -cardinal_speed .* cosd(cardinal_directions)];

    cardinal_expected = [ ...
         0, 0, -1; ... % Wind from North: toward South.
        -1, 0,  0; ... % Wind from East:  toward West.
         0, 0,  1; ... % Wind from South: toward North.
         1, 0,  0];     % Wind from West:  toward East.

    cardinal_error = max(abs(cardinal_actual - cardinal_expected), [], 'all');

    if cardinal_error > tolerance
        error('The cardinal-direction sign convention check failed.');
    end

    %% Report

    if max_component_error > tolerance
        error(['Wind conversion mismatch: maximum component error ', ...
            'is %.3e m/s (tolerance %.3e m/s).'], ...
            max_component_error, tolerance);
    end

    message = sprintf([ ...
        '%d observations checked at %d altitude levels; ', ...
        'maximum component error %.3e m/s.'], ...
        n_samples, numel(heights), max_component_error);

end

function values = read_data_column(data, variable_name)
% Read a named column from either a table or a struct.

    if istable(data)
        if ~ismember(variable_name, data.Properties.VariableNames)
            error('Input wind table is missing variable "%s".', variable_name);
        end
        values = data.(variable_name);

    elseif isstruct(data)
        if ~isfield(data, variable_name)
            error('Input wind struct is missing field "%s".', variable_name);
        end
        values = data.(variable_name);

    else
        error('Wind data must be supplied as a table or struct.');
    end

    values = values(:);

end
