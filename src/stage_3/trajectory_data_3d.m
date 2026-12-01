function [t, states, te, ye, ie] = trajectory_data_3d( ...
    theta, cfg, processed_wind_data, launch_time, tspan)

    % Simulates 3D projectile motion with quadratic drag and wind.
    %
    % Inputs:
    %   theta               - Launch angle in degrees
    %   cfg                 - Configuration struct (v0, g, k)
    %   processed_wind_data - Processed wind data table
    %   launch_time         - Absolute launch datetime
    %   tspan               - Simulation time interval [t0, tf]
    %
    % Outputs:
    %   t      - Simulation time points
    %   states - N x 6 matrix containing:
    %            [x, y, z, vx, vy, vz]

    %% Validate inputs

    if ~isscalar(theta) || ~isfinite(theta)
        error('Launch angle must be a finite scalar.');
    end

    if ~isfield(cfg, 'v0')
        error('Configuration must contain v0.');
    end

    if ~isnumeric(tspan) || numel(tspan) ~= 2 || ...
       any(~isfinite(tspan)) || tspan(2) <= tspan(1)
        error('tspan must contain a valid [start, end] interval.');
    end

    %% Initial conditions

    % State ordering: [x; y; z; vx; vy; vz]
    %
    % Initially, the projectile travels in the vertical xy-plane.
    % Its initial northward velocity is zero.

    z0 = [
        0;
        0;
        0;
        cfg.v0 * cosd(theta);
        cfg.v0 * sind(theta);
        0
    ];

   max_altitude = 180;

    options = odeset('Events', ...
        @(t, z) projectile_events(t, z, max_altitude));

    [t, states, te, ye, ie] = ode45( ...
        ode_function, tspan, z0, options);

end