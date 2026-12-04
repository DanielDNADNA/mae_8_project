function output_path = save_interpolation_data( ...
    interpolation_data, output_dir, filename)

    % Saves the interpolated horizontal wind field as a CSV.
    %
    % Inputs:
    %   interpolation_data - Struct returned by plot_wind_field
    %   output_dir         - Directory for output CSV
    %   filename           - Output filename

    %% Validate inputs

    required_fields = {'times', 'altitudes', 'eastward', 'northward'};

    for i = 1:numel(required_fields)
        if ~isfield(interpolation_data, required_fields{i})
            error('Missing interpolation field: %s', required_fields{i});
        end
    end

    times = interpolation_data.times;
    altitudes = interpolation_data.altitudes;

    expected_size = [numel(altitudes), numel(times)];

    if ~isequal(size(interpolation_data.eastward), expected_size) || ...
       ~isequal(size(interpolation_data.northward), expected_size)
        error('Interpolated component dimensions do not match the grid.');
    end

    if any(~isfinite(interpolation_data.eastward(:))) || ...
       any(~isfinite(interpolation_data.northward(:)))
        error('Interpolation data contains non-finite values.');
    end

    %% Prepare output directory

    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    output_path = fullfile(output_dir, filename);

    %% Convert grid into a table

    [time_grid, altitude_grid] = meshgrid(times, altitudes);

    wind_table = table( ...
        time_grid(:), ...
        altitude_grid(:), ...
        interpolation_data.eastward(:), ...
        interpolation_data.northward(:), ...
        'VariableNames', { ...
            'time', ...
            'altitude_m', ...
            'wind_east_mps', ...
            'wind_north_mps'});

    %% Save CSV

    writetable(wind_table, output_path);

    fprintf('Interpolation data saved: %s\n', output_path);

end