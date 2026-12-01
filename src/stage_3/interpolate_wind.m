function wind = interpolate_wind(query_time, altitude, processed_wind_data)
    % Interpolates the horizontal wind velocity at a given time and altitude.
    %
    % Inputs:
    %   query_time          - Absolute datetime at which to evaluate wind
    %   altitude            - Projectile altitude in meters
    %   processed_wind_data - Table returned by process_wind_data
    %
    % Output:
    %   wind - 3x1 wind velocity vector [wx; wy; wz] in m/s
    %
    % Coordinate convention:
    %   x = East, y = Up, z = North
    % Consnt wind profile below 10m

    %% Validate inputs

    if ~istable(processed_wind_data)
        error('processed_wind_data must be a MATLAB table.');
    end

    if ~isdatetime(query_time) || ~isscalar(query_time) || isnat(query_time)
        error('query_time must be a valid scalar datetime.');
    end

    if ~isscalar(altitude) || ~isfinite(altitude)
        error('altitude must be a finite scalar.');
    end

    if ~ismember('time', processed_wind_data.Properties.VariableNames)
        error('Wind data must contain a time column.');
    end

    %% Define measurement heights

    heights = [10, 80, 120, 180];

    %% Sort observations chronologically

    times = processed_wind_data.time;

    if ~isdatetime(times) || any(isnat(times))
        error('The time column must contain valid datetime values.');
    end

    [times, order] = sort(times);
    processed_wind_data = processed_wind_data(order, :);

    % Convert timestamps to elapsed seconds for interpolation.
    time_seconds = seconds(times - times(1));
    query_seconds = seconds(query_time - times(1));

    % Reject duplicate timestamps.
    if any(diff(time_seconds) <= 0)
        error('Wind data must have unique timestamps.');
    end

    % Require query time to use the same time zone as the dataset.
    if ~strcmp(query_time.TimeZone, times.TimeZone)
        error('query_time and wind data must use the same time zone.');
    end

    % Do not extrapolate beyond the available time observations.
    if query_seconds < time_seconds(1) || query_seconds > time_seconds(end)
        error('Requested time is outside the wind data interval.');
    end

    %% Handle altitude boundaries

    % Use the 10 m wind measurement below 10 m.
    altitude = max(altitude, 10);

    % Clamp altitude to the available interpolation domain.
    altitude = min(max(altitude, heights(1)), heights(end));

    %% Extract Cartesian wind components

    n_times = height(processed_wind_data);

    wx_data = zeros(n_times, numel(heights));
    wz_data = zeros(n_times, numel(heights));

    for j = 1:numel(heights)
        h = heights(j);

        x_name = sprintf('x_%dm', h);
        z_name = sprintf('z_%dm', h);

        if ~ismember(x_name, processed_wind_data.Properties.VariableNames) || ...
           ~ismember(z_name, processed_wind_data.Properties.VariableNames)
            error('Missing wind component columns for altitude %d m.', h);
        end

        wx_data(:, j) = processed_wind_data.(x_name);
        wz_data(:, j) = processed_wind_data.(z_name);
    end

    if any(~isfinite(wx_data(:))) || any(~isfinite(wz_data(:)))
        error('Wind component data contains missing or non-finite values.');
    end

    %% Perform bilinear interpolation

    % Interpolate East-West and North-South components independently.
    wx = interp2(heights, time_seconds, wx_data, ...
                 altitude, query_seconds, 'linear');

    wz = interp2(heights, time_seconds, wz_data, ...
                 altitude, query_seconds, 'linear');

    %% Return the 3D wind vector

    % No vertical wind component is available in the requested dataset.
    wind = [wx; 0; wz];

end