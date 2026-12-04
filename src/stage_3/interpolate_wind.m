function wind = interpolate_wind(query_time, altitude, processed_wind_data)
    % Interpolates horizontal wind velocity at a given time and altitude.
    %
    % Inputs:
    %   query_time          - Absolute datetime
    %   altitude            - Altitude in meters
    %   processed_wind_data - Processed wind data table
    %
    % Output:
    %   wind - 3x1 velocity vector [wx; wy; wz]
    %
    % Coordinate convention:
    %   x = East
    %   y = Up
    %   z = North

    %% Validate inputs

    if ~istable(processed_wind_data)
        error('processed_wind_data must be a table.');
    end

    if ~isdatetime(query_time) || ...
            ~isscalar(query_time) || isnat(query_time)
        error('query_time must be a valid scalar datetime.');
    end

    if ~isscalar(altitude) || ~isnumeric(altitude) || ...
            ~isfinite(altitude)
        error('altitude must be a finite numeric scalar.');
    end

    if ~ismember('time', processed_wind_data.Properties.VariableNames)
        error('Wind data must contain a time column.');
    end

    %% Define measurement heights

    heights = [10, 80, 120, 180];

    %% Sort observations chronologically

    processed_wind_data = sortrows(processed_wind_data, 'time');

    times = processed_wind_data.time;

    if ~isdatetime(times) || any(isnat(times))
        error('Wind data must contain valid datetime values.');
    end

    % Ensure timestamps have the same time zone.
    if ~strcmp(query_time.TimeZone, times.TimeZone)
        error('query_time and wind data must use the same time zone.');
    end

    % Convert timestamps to elapsed seconds.
    time_seconds = seconds(times - times(1));
    query_seconds = seconds(query_time - times(1));

    % Reject duplicate timestamps.
    if any(diff(time_seconds) <= 0)
        error('Wind data must have unique timestamps.');
    end

    % Reject times outside the available dataset.
    if query_seconds < time_seconds(1) || ...
            query_seconds > time_seconds(end)
        error('Requested time is outside the wind data interval.');
    end

    %% Handle altitude boundaries

    % Constant extension below 10 m and above 180 m.
    altitude = min(max(altitude, heights(1)), heights(end));

    %% Extract Cartesian wind components

    n_times = height(processed_wind_data);

    wx_data = zeros(n_times, numel(heights));
    wz_data = zeros(n_times, numel(heights));

    for j = 1:numel(heights)

        h = heights(j);

        x_name = sprintf('x_%dm', h);
        z_name = sprintf('z_%dm', h);

        wx_data(:, j) = processed_wind_data.(x_name);
        wz_data(:, j) = processed_wind_data.(z_name);

    end

    if any(~isfinite(wx_data(:))) || any(~isfinite(wz_data(:)))
        error('Wind component data contains non-finite values.');
    end

    %% Bilinear interpolation

    wx = interp2(heights, time_seconds, wx_data, ...
        altitude, query_seconds, 'linear');

    wz = interp2(heights, time_seconds, wz_data, ...
        altitude, query_seconds, 'linear');

    %% Assemble wind vector

    wind = [
        wx;
        0;
        wz
    ];

end