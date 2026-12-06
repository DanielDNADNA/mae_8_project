function [t, states, te, ye, ie] = trajectory_data_3d( ...
    theta_deg, azimuth_deg, cfg, processed_wind_data, ...
    launch_time, tspan, initial_position)
%TRAJECTORY_DATA_3D Simulate a 3D projectile trajectory.


    % Default to the origin for backward compatibility with Stage 3.
    if nargin < 7 || isempty(initial_position)
        initial_position = [0; 0; 0];
    end

    % Validate and normalize the initial position.
    validateattributes(initial_position, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    initial_position = initial_position(:);

    %% Initial velocity components

    vx0 = cfg.v0 * cosd(theta_deg) * cosd(azimuth_deg);
    vy0 = cfg.v0 * sind(theta_deg);
    vz0 = cfg.v0 * cosd(theta_deg) * sind(azimuth_deg);

    initial_state = [initial_position; vx0; vy0; vz0];

    %% Configure ODE solver

    ode_function = @(time, state) projectile_ode_3d( ...
        time, state, cfg, processed_wind_data, launch_time);

    max_altitude = 180;

    options = odeset('Events', ...
        @(time, state) projectile_events( ...
            time, state, max_altitude));

    %% Integrate trajectory

    [t, states, te, ye, ie] = ode45( ...
        ode_function, tspan, initial_state, options);

end