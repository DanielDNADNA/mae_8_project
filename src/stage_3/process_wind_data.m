function processed_wind_data = process_wind_data(wind_data)
    % Converts meteorological wind measurements into Cartesian components.
    %
    % Coordinate convention:
    %   x = East
    %   y = Up
    %   z = North
    %
    % Wind direction is meteorological direction:
    %   0 degrees   = from North
    %   90 degrees  = from East
    %   180 degrees = from South
    %   270 degrees = from West

    n = height(wind_data);

    heights = [10, 80, 120, 180];

    processed_wind_data = table( ...
        wind_data.time, 'VariableNames', {'time'});

    for h = heights

        speed = wind_data.(sprintf('wind_speed_%dm', h));
        direction = wind_data.(sprintf('wind_direction_%dm', h));

        % Eastward component
        processed_wind_data.(sprintf('x_%dm', h)) = ...
            -speed .* sind(direction);

        % Vertical component (not provided by the dataset)
        processed_wind_data.(sprintf('y_%dm', h)) = ...
            zeros(n, 1);

        % Northward component
        processed_wind_data.(sprintf('z_%dm', h)) = ...
            -speed .* cosd(direction);

    end

    % Preserve gust measurements separately.
    if ismember('wind_gusts_10m', wind_data.Properties.VariableNames)
        processed_wind_data.gust_10m = wind_data.wind_gusts_10m;
    end

end