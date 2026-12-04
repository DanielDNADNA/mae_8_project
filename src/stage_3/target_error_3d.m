function [position_error, final_position, t, states, is_valid] = ...
    target_error_3d(theta_deg, azimuth_deg, flight_time, ...
                    cfg, processed_wind_data, launch_time)
%TARGET_ERROR_3D Simulate a 3D projectile trajectory and evaluate its
%position error relative to the target.
%
% Inputs:
%   theta_deg           - Elevation angle above horizontal (degrees)
%   azimuth_deg         - Horizontal azimuth measured from +x toward +z
%                         (degrees)
%   flight_time         - Time at which to evaluate the projectile (s)
%   cfg                 - Configuration structure
%   processed_wind_data - Processed wind data
%   launch_time         - Datetime corresponding to t = 0
%
% Outputs:
%   position_error - [dx; dy; dz], final position minus target (m)
%   final_position - Projectile position at flight_time (m)
%   t              - Solver time points (s)
%   states         - Solver states [x, y, z, vx, vy, vz]
%   is_valid       - True if the projectile reaches flight_time without
%                    triggering a terminal event beforehand

    %% 1. Validate target configuration

    required_fields = {'x', 'y', 'z'};

    if ~isstruct(cfg)
        error('cfg must be a structure.');
    end

    for i = 1:numel(required_fields)

        field = required_fields{i};

        if ~isfield(cfg, field)
            error('Missing configuration field: cfg.%s', field);
        end

        if ~isscalar(cfg.(field)) || ~isfinite(cfg.(field))
            error('cfg.%s must be a finite scalar.', field);
        end

    end

    %% 2. Validate flight time

    if ~isscalar(flight_time) || ...
            ~isfinite(flight_time) || flight_time <= 0
        error('flight_time must be a positive finite scalar.');
    end

    %% 3. Run forward trajectory simulation

    tspan = [0, flight_time];

    [t, states, ~, ~, ~] = trajectory_data_3d( ...
        theta_deg, azimuth_deg, cfg, ...
        processed_wind_data, launch_time, tspan);

    %% 4. Extract final position

    final_position = states(end, 1:3).';

    target_position = [cfg.x; cfg.y; cfg.z];

    %% 5. Determine trajectory validity

    time_tolerance = 1e-8 * max(1, flight_time);

    reached_flight_time = ...
        abs(t(end) - flight_time) <= time_tolerance;

    finite_final_position = all(isfinite(final_position));

    is_valid = reached_flight_time && finite_final_position;

    %% 6. Calculate position error

    if is_valid

        position_error = final_position - target_position;

    else

        % A terminal event occurred before the requested flight time.
        position_error = nan(3, 1);

    end

end