% grabs the wind data for a desired time interval
% year and month are assumed to be 2025 November 
% format: ["dayThour", "dayThour"] or ["dayThour"] for one time
% all in numeric format, hour in military time
% no need to prepend 0 to hours less than 10

function wind_data = load_api(path, t_interval)

    T = readtable(path);

    hour = [];
    day = [];

    for time = t_interval
        hour(end+1) = valhour(extractAfter(time,"T"));
        day(end+1) = (extractBefore(time, "T"));
    end

    time_range = [];

    if numel(hour) == 1 && numel(day) == 1
        time_range(end+1) = sprintf("2025-11-%dT%02d:00", day(1), hour(1));

    elseif numel(hour) == numel(day) && numel(hour) == 2 && day(1) ~= day(2) && day(1) <= day(2)
        time_range(end+1) = sprintf("2025-11-%dT%02d:00", day(1), hour(1));
        time_range(end+1) = sprintf("2025-11-%dT%02d:00", day(2), hour(2));
    else 
        error("Incorrect format")
    end

    if numel(time_range) == 1
        indices = T.Time == time_range(1);
    else
        indices = isbetween(T.Time, time_range(1), time_range(2));
    end

    wind_data = T(indices, :);

end