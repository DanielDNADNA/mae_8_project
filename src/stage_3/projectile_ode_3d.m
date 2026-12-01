function dzdt = projectile_ode_3d(t, z, cfg, processed_wind_data, launch_time)
    % 3D projectile motion with quadratic drag and optional wind.
    %
    % State:
    %   z = [x; y; z; vx; vy; vz]
    %
    % Inputs:
    %   t                   - Elapsed simulation time (seconds)
    %   z                   - Current state vector
    %   cfg                 - Configuration struct containing:
    %                           g        - Gravitational acceleration
    %                           k        - Quadratic drag coefficient
    %                           use_wind - Wind enable/disable switch
    %   processed_wind_data - Processed wind data table
    %   launch_time         - Absolute datetime of projectile launch
    %                         (required only when wind is enabled)
    %
    % Output:
    %   dzdt - Time derivative of the state vector
    %
    % Coordinate convention:
    %   x = East
    %   y = Up
    %   z = North

    %% Validate inputs

    if ~isnumeric(z) || ~isreal(z) || numel(z) ~= 6 || ...
            any(~isfinite(z(:)))
        error('State vector must contain six finite real numeric values.');
    end

    if ~isnumeric(t) || ~isreal(t) || ~isscalar(t) || ~isfinite(t)
        error('Simulation time must be a finite real scalar.');
    end

    if ~isstruct(cfg) || ~isfield(cfg, 'g') || ...
            ~isfield(cfg, 'k') || ~isfield(cfg, 'use_wind')
        error('Configuration must contain g, k, and use_wind.');
    end

    if ~isnumeric(cfg.g) || ~isscalar(cfg.g) || ...
            ~isreal(cfg.g) || ~isfinite(cfg.g) || cfg.g <= 0
        error('cfg.g must be a positive finite scalar.');
    end

    if ~isnumeric(cfg.k) || ~isscalar(cfg.k) || ...
            ~isreal(cfg.k) || ~isfinite(cfg.k) || cfg.k < 0
        error('cfg.k must be a nonnegative finite scalar.');
    end

    if ~(islogical(cfg.use_wind) || isnumeric(cfg.use_wind)) || ...
            ~isscalar(cfg.use_wind) || ~isreal(cfg.use_wind) || ...
            ~isfinite(cfg.use_wind) || ~ismember(cfg.use_wind, [0 1])
        error('cfg.use_wind must be a logical scalar or numeric 0/1.');
    end

    %% Extract position and velocity

    z = z(:);

    position = z(1:3);
    velocity = z(4:6);

    %% Obtain wind velocity

    if cfg.use_wind

        % Validate launch timestamp.
        if ~isdatetime(launch_time) || ...
                ~isscalar(launch_time) || isnat(launch_time)
            error(['launch_time must be a valid scalar datetime ' ...
                   'when wind is enabled.']);
        end

        % Validate wind data.
        if ~istable(processed_wind_data) || isempty(processed_wind_data)
            error('Valid processed wind data is required when wind is enabled.');
        end

        % Convert elapsed simulation time to absolute weather time.
        weather_time = launch_time + seconds(t);

        % Interpolate wind at current altitude and weather time.
        wind = interpolate_wind( ...
            weather_time, position(2), processed_wind_data);

    else

        % Still-air condition.
        wind = zeros(3, 1);

    end

    %% Calculate relative velocity

    % Drag depends on velocity relative to the surrounding air.
    relative_velocity = velocity - wind;

    relative_speed = norm(relative_velocity);

    %% Calculate acceleration

    % Quadratic aerodynamic drag.
    acceleration = -cfg.k * relative_speed * relative_velocity;

    % Gravitational acceleration acts in the negative y direction.
    acceleration(2) = acceleration(2) - cfg.g;

    %% Assemble state derivative

    dzdt = [
        velocity;
        acceleration
    ];

end