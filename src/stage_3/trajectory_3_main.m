
%% Stage 3: 3D Projectile Motion with Wind

clear;
clc;
close all;

%% 1. Project setup

stage3_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(stage3_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));
addpath(stage3_dir);

cfg = config_project();

% Check required configuration fields.
required_fields = {'x', 'y', 'z', 'v0', 'g', 'k', 'use_wind'};

for i = 1:numel(required_fields)
    if ~isfield(cfg, required_fields{i})
        error('Missing configuration field: cfg.%s', ...
            required_fields{i});
    end
end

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

launch_time = datetime(2025, 11, 18, 12, 0, 0, ...
    'TimeZone', 'America/Los_Angeles');

target_position = [cfg.x; cfg.y; cfg.z];

fprintf('\nTarget position:\n');
fprintf('  x = %.4f m\n', cfg.x);
fprintf('  y = %.4f m\n', cfg.y);
fprintf('  z = %.4f m\n', cfg.z);

weather_start = processed_wind_data.time(1);
weather_end = processed_wind_data.time(end);

% Validate the weather interval when wind is enabled.
if cfg.use_wind

    if launch_time < weather_start || launch_time > weather_end
        error('Launch time falls outside the available weather data.');
    end

end

%% 4. Generate initial guesses

% Horizontal distance to the target.
horizontal_distance = hypot(cfg.x, cfg.z);

if horizontal_distance <= eps
    error(['This initial-guess procedure requires nonzero horizontal ', ...
        'target displacement. A separate initial-guess strategy is ', ...
        'needed when the target lies directly above or below launch.']);
end

% Estimate azimuth from the horizontal target displacement.
% Azimuth is measured from +x toward +z.
azimuth_guess = atan2d(cfg.z, cfg.x);

% Vacuum ballistic estimates for low- and high-angle trajectories.
discriminant = cfg.v0^4 - ...
    cfg.g * (cfg.g * horizontal_distance^2 + ...
    2 * cfg.y * cfg.v0^2);

if discriminant >= 0

    theta_low = atand((cfg.v0^2 - sqrt(discriminant)) / ...
        (cfg.g * horizontal_distance));

    theta_high = atand((cfg.v0^2 + sqrt(discriminant)) / ...
        (cfg.g * horizontal_distance));

    theta_guesses = [theta_low; theta_high];

else

    warning(['Target is outside the vacuum ballistic reachability ', ...
        'region. Using generic initial elevation guesses instead.']);

    theta_guesses = [45; 75];

end

% Estimate flight times from horizontal velocity.
initial_flight_times = horizontal_distance ./ ...
    (cfg.v0 .* cosd(theta_guesses));

% Each row: [elevation, azimuth, flight time].
initial_guesses = [
    theta_guesses, ...
    repmat(azimuth_guess, numel(theta_guesses), 1), ...
    initial_flight_times
];

fprintf('\nInitial guesses:\n');

disp(array2table(initial_guesses, ...
    'VariableNames', {'theta_deg', 'azimuth_deg', 'flight_time'}));

% Check that initial guesses fall within the available weather interval.
if cfg.use_wind

    available_weather_time = seconds(weather_end - launch_time);

    if any(initial_flight_times > available_weather_time)
        error(['An initial flight-time guess exceeds the available ', ...
            'weather-data interval.']);
    end

end

%% 5. Find launch angles

data_dir = fullfile(project_root, 'data');

[solutions, history] = find_launch_angles_3d( ...
    initial_guesses, cfg, processed_wind_data, ...
    launch_time, data_dir);

fprintf('\nRoot-finding results:\n');
disp(solutions);

%% 6. Filter converged solutions

% Maximum accepted position residual.
target_tolerance_m = 1e-3;

valid_solutions = solutions.accepted;

accepted_indices = find(valid_solutions);

if isempty(accepted_indices)

    warning(['No solutions passed the convergence criteria. ', ...
        'No trajectory videos will be generated.']);

else

    fprintf('\nAccepted %d of %d solutions.\n', ...
        numel(accepted_indices), height(solutions));

end

%% 7. Simulate and export accepted trajectories

video_path = fullfile(project_root, 'output', 'videos');

if ~isfolder(video_path)
    mkdir(video_path);
end

for i = 1:numel(accepted_indices)

    solution_row = accepted_indices(i);

    trajectory_index = solutions.run(solution_row);

    theta = solutions.theta_deg(solution_row);
    azimuth = solutions.azimuth_deg(solution_row);
    flight_time = solutions.flight_time(solution_row);

    fprintf('\n========================================\n');
    fprintf('Simulating trajectory %d\n', trajectory_index);
    fprintf('========================================\n');

    fprintf('Elevation:   %.8f degrees\n', theta);
    fprintf('Azimuth:     %.8f degrees\n', azimuth);
    fprintf('Flight time: %.8f seconds\n', flight_time);

    %% Integrate trajectory

    tspan = [0, flight_time];

    [t, states, te, ye, ie] = trajectory_data_3d( ...
        theta, azimuth, cfg, processed_wind_data, ...
        launch_time, tspan);

    % Confirm that the trajectory reached the requested evaluation time.
    time_tolerance = 1e-8 * max(1, flight_time);

    if abs(t(end) - flight_time) > time_tolerance

        warning(['Trajectory %d terminated before reaching its ', ...
            'requested flight time. Skipping video export.'], ...
            trajectory_index);

        continue;

    end

    %% Report termination event

    if isempty(ie)

        fprintf('No termination event occurred before flight_time.\n');

    else

        switch ie(end)

            case 1
                fprintf('Ground impact at t = %.6f s.\n', te(end));

            case 2
                warning('180 m altitude boundary reached at t = %.6f s.', ...
                    te(end));

        end

    end

    %% Extract trajectory coordinates

    x_pos = states(:, 1);
    y_pos = states(:, 2);
    z_pos = states(:, 3);

    final_position = [x_pos(end); y_pos(end); z_pos(end)];

    final_error = final_position - target_position;

    fprintf('\nFinal position:\n');
    fprintf('  x = %.6f m\n', final_position(1));
    fprintf('  y = %.6f m\n', final_position(2));
    fprintf('  z = %.6f m\n', final_position(3));

    fprintf('\nFinal target error:\n');
    fprintf('  dx = %.8e m\n', final_error(1));
    fprintf('  dy = %.8e m\n', final_error(2));
    fprintf('  dz = %.8e m\n', final_error(3));
    fprintf('  Norm = %.8e m\n', norm(final_error));

    if norm(final_error) > target_tolerance_m

        warning(['Trajectory %d did not reproduce the root-finder ', ...
            'residual within the acceptance tolerance. Skipping video.'], ...
            trajectory_index);

        continue;

    end

    %% Save trajectory video

    video_filename = sprintf( ...
        ['stage_3_trajectory_%d, %.4f, %.4f, ', ...
         '%.4f, %.4f, %.4f.mp4'], ...
        trajectory_index, theta, azimuth, ...
        x_pos(end), y_pos(end), z_pos(end));

    plot_trajectory_3d(t, states, video_path, video_filename);

    fprintf('Saved trajectory video: %s\n', video_filename);

end

%% 8. Plot and save interpolated wind field

interpolation_data = plot_wind_field(processed_wind_data);

interpolation_path = fullfile(project_root, 'animations');

if ~isfolder(interpolation_path)
    mkdir(interpolation_path);
end

start_time = processed_wind_data.time(1);
end_time = processed_wind_data.time(end);

start_time.Format = 'yyyyMMdd_HHmm';
end_time.Format = 'yyyyMMdd_HHmm';

interpolation_filename = sprintf( ...
    'stage_3_interpolation_%s_to_%s.csv', ...
    char(start_time), char(end_time));

save_interpolation_data( ...
    interpolation_data, interpolation_path, interpolation_filename);

%% 9. Completion

fprintf('\nStage 3 execution completed.\n');
