function wind_data = load_api(path, t_interval)
    % Loads wind data for a desired time interval.
    %
    % Year and month are assumed to be November 2025.
    %
    % Input format:
    %   ["dayThour", "dayThour"] - Select an inclusive time interval.
    %   ["dayThour"]             - Select a single timestamp.
    %
    % Examples:
    %   ["18T00", "19T23"]
    %   ["18T12"]
    %
    % Hours use military time. Leading zeros are optional.
    %
    % Output:
    %   wind_data - Table containing the selected wind observations.

    %% Validate inputs

    if ~isfile(path)
        error('CSV file not found: %s', path);
    end

    t_interval = string(t_interval);

    if numel(t_interval) < 1 || numel(t_interval) > 2
        error('Provide one timestamp or two interval endpoints.');
    end

    %% Parse requested timestamps

    day = str2double(extractBefore(t_interval, "T"));
    hour = str2double(extractAfter(t_interval, "T"));

    if any(~isfinite(day)) || any(~isfinite(hour)) || ...
            any(day < 1 | day > 30) || ...
            any(day ~= fix(day)) || ...
            any(hour < 0 | hour > 23) || ...
            any(hour ~= fix(hour))
        error('Invalid timestamp. Expected format: "DDTHH".');
    end

    time_range = datetime(2025, 11, day, hour, 0, 0, ...
        'TimeZone', 'America/Los_Angeles');

    if numel(time_range) == 2 && time_range(1) > time_range(2)
        error('Start time must precede end time.');
    end

    %% Read CSV

    % Preserve original CSV column headers.
    T = readtable(path, 'VariableNamingRule', 'preserve');

    %% Identify and convert time column

    variable_names = T.Properties.VariableNames;

    time_idx = find(strcmpi(strtrim(variable_names), 'time'), 1);

    if isempty(time_idx)
        error('CSV does not contain a time column.');
    end

    time_name = variable_names{time_idx};
    csv_times = T.(time_name);

    if ~isdatetime(csv_times)
        csv_times = datetime(string(csv_times), ...
            'InputFormat', 'yyyy-MM-dd''T''HH:mm', ...
            'TimeZone', 'America/Los_Angeles');
    else
        csv_times.TimeZone = 'America/Los_Angeles';
    end

    if any(isnat(csv_times))
        error('CSV contains invalid timestamps.');
    end

    % Standardize the time column name.
    T.(time_name) = csv_times;
    T.Properties.VariableNames{time_idx} = 'time';

    %% Normalize wind column names

    % Remove units from column names so that they match the names
    % expected by process_wind_data.m.

    heights = [10, 80, 120, 180];

    for h = heights

        expected_names = {
            sprintf('wind_speed_%dm', h)
            sprintf('wind_direction_%dm', h)
        };

        for j = 1:numel(expected_names)

            variable_names = string(T.Properties.VariableNames);

            idx = find(startsWith(variable_names, ...
                expected_names{j}, 'IgnoreCase', true), 1);

            if isempty(idx)
                error('Missing CSV column: %s', expected_names{j});
            end

            T.Properties.VariableNames{idx} = expected_names{j};

        end
    end

    % Gusts are optional for the interpolation, but preserve them if present.
    variable_names = string(T.Properties.VariableNames);

    gust_idx = find(startsWith(variable_names, ...
        'wind_gusts_10m', 'IgnoreCase', true), 1);

    if ~isempty(gust_idx)
        T.Properties.VariableNames{gust_idx} = 'wind_gusts_10m';
    end

    %% Select requested observations

    if numel(time_range) == 1

        indices = T.time == time_range(1);

    else

        % Inclusive interval: both endpoints are included.
        indices = T.time >= time_range(1) & ...
                  T.time <= time_range(2);

    end

    wind_data = T(indices, :);

    if isempty(wind_data)
        error('No wind observations found in the requested interval.');
    end

end