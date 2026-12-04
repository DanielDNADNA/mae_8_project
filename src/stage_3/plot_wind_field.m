function interpolation_data = plot_wind_field(processed_wind_data)
    % Plots the interpolated horizontal wind field and raw observations.
    %
    % Input:
    %   processed_wind_data - Processed hourly wind data table.
    %
    % Coordinate convention:
    %   x = East
    %   y = Up
    %   z = North

    %% Define visualization grid

    field_times = processed_wind_data.time(1):minutes(30): ...
        processed_wind_data.time(end);

    field_altitudes = 0:5:180;

    field_time_hours = hours( ...
        field_times - processed_wind_data.time(1));

    %% Evaluate interpolated wind field

    east_field = zeros(numel(field_altitudes), numel(field_times));
    north_field = zeros(numel(field_altitudes), numel(field_times));

    for i = 1:numel(field_times)

        for j = 1:numel(field_altitudes)

            wind = interpolate_wind( ...
                field_times(i), field_altitudes(j), processed_wind_data);

            east_field(j, i) = wind(1);
            north_field(j, i) = wind(3);

        end

    end

    %% Prepare raw observations

    measurement_heights = [10, 80, 120, 180];

    raw_time_hours = hours( ...
        processed_wind_data.time - processed_wind_data.time(1));

    [raw_time_grid, raw_height_grid] = meshgrid( ...
        raw_time_hours, measurement_heights);

    raw_east = [
        processed_wind_data.x_10m.';
        processed_wind_data.x_80m.';
        processed_wind_data.x_120m.';
        processed_wind_data.x_180m.'
    ];

    raw_north = [
        processed_wind_data.z_10m.';
        processed_wind_data.z_80m.';
        processed_wind_data.z_120m.';
        processed_wind_data.z_180m.'
    ];

    %% Plot Eastward wind component

    figure('Name', 'Interpolated Wind Field');

    subplot(1, 2, 1);

    imagesc(field_time_hours, field_altitudes, east_field);
    set(gca, 'YDir', 'normal');

    hold on;

    scatter(raw_time_grid(:), raw_height_grid(:), ...
        16, raw_east(:), 'filled', 'MarkerEdgeColor', 'k');

    xlabel('Hours Since Start of Weather Dataset');
    ylabel('Altitude (m)');
    title('Eastward Wind Component');

    cb = colorbar;
    cb.Label.String = 'Eastward wind velocity (m/s)';
    grid on;

    %% Plot Northward wind component

    subplot(1, 2, 2);

    imagesc(field_time_hours, field_altitudes, north_field);
    set(gca, 'YDir', 'normal');

    hold on;

    scatter(raw_time_grid(:), raw_height_grid(:), ...
        16, raw_north(:), 'filled', 'MarkerEdgeColor', 'k');

    xlabel('Hours Since Start of Weather Dataset');
    ylabel('Altitude (m)');
    title('Northward Wind Component');

    cb = colorbar;
    cb.Label.String = 'Northward wind velocity (m/s)';
    grid on;

    sgtitle('Interpolated Horizontal Wind Field');

    interpolation_data = struct( ...
        'times', field_times, ...
        'altitudes', field_altitudes, ...
        'eastward', east_field, ...
        'northward', north_field);

end