%% Stage 3: 3D Projectile Motion with Wind

clear;
clc;
close all;

%% 1. Project setup

stage3_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(stage3_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));

cfg = config_project();

%% 2. Load and process weather data

wind_csv_path = fullfile(project_root, 'data', 'wind_data.csv');

if ~isfile(wind_csv_path)
    error('Wind CSV file not found: %s', wind_csv_path);
end

t_interval = ["18T00", "19T23"];

wind_data = load_api(wind_csv_path, t_interval);

if height(wind_data) ~= 48
    warning('Expected 48 hourly observations, received %d.', ...
        height(wind_data));
end

processed_wind_data = process_wind_data(wind_data);
processed_wind_data = sortrows(processed_wind_data, 'time');

fprintf('Loaded %d hourly wind observations.\n', ...
    height(processed_wind_data));

%% 3. Define simulation conditions

theta = 45;

launch_time = datetime(2025, 11, 18, 12, 0, 0, ...
    'TimeZone', 'America/Los_Angeles');

tspan = [0, 10];

weather_start = processed_wind_data.time(1);
weather_end = processed_wind_data.time(end);

if launch_time < weather_start || launch_time > weather_end
    error('Launch time falls outside the available weather data.');
end

if launch_time + seconds(tspan(2)) > weather_end
    error('Simulation interval extends beyond weather data.');
end

%% 4. Run simulation

[t, states, te, ye, ie] = trajectory_data_3d( ...
    theta, cfg, processed_wind_data, launch_time, tspan);

fprintf('Simulation completed with %d output points.\n', numel(t));

%% 5. Report termination event

if isempty(ie)

    warning('No termination event occurred before the end of tspan.');

else

    switch ie(end)
        case 1
            fprintf('Ground impact at t = %.3f s.\n', te(end));

        case 2
            warning('180 m altitude boundary reached at t = %.3f s.', ...
                te(end));
    end

end

%% 6. Visualize results

plot_trajectory_3d(states);

plot_wind_field(processed_wind_data);