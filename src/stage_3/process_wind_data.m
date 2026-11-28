% converts extract the components of wind in this format: 
% [x;y;z] = [-Vsin(theta); 0; -Vcos(theta)]
% y is the vertical axis

function processed_wind_data = process_wind_data(wind_data)

    n = height(wind_data);
    heights = [10, 80, 120, 180];

    % Preserve timestamps
    processed_wind_data = table(wind_data.time, ...
        'VariableNames', {'time'});

    for h = heights

        speed = wind_data.(sprintf('wind_speed_%dm', h));
        direction = wind_data.(sprintf('wind_direction_%dm', h));

        processed_wind_data.(sprintf('x_%dm', h)) = ...
            -speed .* sind(direction);

        processed_wind_data.(sprintf('y_%dm', h)) = ...
            -speed .* cosd(direction);

        processed_wind_data.(sprintf('z_%dm', h)) = ...
            zeros(n, 1);

    end

    % Preserve gust data separately; it is not an independent wind vector.
    if ismember('wind_gusts_10m', wind_data.Properties.VariableNames)
        processed_wind_data.gust_10m = wind_data.wind_gusts_10m;
    end

end