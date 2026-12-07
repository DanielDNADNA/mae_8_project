function result = simulateAndEvaluateShot( ...
    theta_deg, azimuth_deg, cfg, processed_wind_data, ...
    launch_time, tspan, launcher_position, ...
    surface_point, surface_normal, ...
    projectile_radius, puck_radius, ...
    fire_time, puck_state_fcn, podium_basis, obstacles)
%SIMULATEANDEVALUATESHOT Simulate and evaluate one projectile shot.
%
% Inputs:
%   theta_deg           - Projectile launch elevation angle (degrees)
%   azimuth_deg         - Projectile launch azimuth angle (degrees)
%   cfg                 - Projectile configuration, optionally including:
%                         cfg.obst: N-by-4 obstacle matrix
%                         [u_center, v_center, radius, height]
%   processed_wind_data - Processed wind data
%   launch_time         - Datetime used for wind interpolation
%   tspan               - Projectile integration time interval
%   launcher_position   - Initial projectile position (3-element vector)
%   surface_point       - Point on the arena contact plane
%   surface_normal      - Surface normal pointing toward the projectile
%   projectile_radius   - Projectile radius
%   puck_radius         - Puck radius
%   fire_time           - Shot firing time in the puck simulation's
%                         time coordinate (seconds)
%   puck_state_fcn      - Function handle accepting a time and returning
%                         N-by-3 world-space puck centre positions
%   podium_basis        - OPTIONAL 3-by-3 orthonormal
%                         podium basis [ex, ey, n].
%                         Required when cfg.obst is nonempty.
%
% Output:
%   result              - Struct containing:
%       status              - 'evaluated', 'no_surface_impact',
%                             or 'obstacle_collision'
%       hit                 - Whether any puck was hit
%       impact              - Surface impact information
%       puckQueryTime       - Time at which puck positions were queried
%       collision           - Output from evaluateShot
%       obstacleCollision   - Output from findProjectileObstacleCollision
%       obstacleBlockedShot - Whether an obstacle prevented the shot
%       te, ye, ie          - Projectile ODE event information
%
% Backward compatibility:
%   The original 13-input interface remains supported when no obstacles
%   are configured. The optional podium_basis argument is appended.

     %% 1. Resolve optional scenario inputs

    % The 14th input is the optional podium basis.
    if nargin < 14
        podium_basis = [];
    end

    % The 15th input explicitly specifies scenario obstacles.
    % Only fall back to cfg.obst for older callers that do not
    % supply the 15th argument.

    if nargin < 15

        if isfield(cfg,'obst') && ~isempty(cfg.obst)
            obstacles = cfg.obst;
        else
            obstacles = zeros(0,4);
        end

    end

    %% Validate inputs

    validateattributes(theta_deg, {'numeric'}, ...
        {'real', 'finite', 'scalar'});

    validateattributes(azimuth_deg, {'numeric'}, ...
        {'real', 'finite', 'scalar'});

    validateattributes(launcher_position, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_point, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_normal, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(projectile_radius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(puck_radius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(fire_time, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});

    if ~isa(puck_state_fcn, 'function_handle')
        error('puck_state_fcn must be a function handle.');
    end

     %% 3. Use resolved scenario obstacle geometry

    obst = obstacles;

    %% Validate podium basis

    normalMagnitude = norm(surface_normal);

    if normalMagnitude == 0
        error('surface_normal must be nonzero.');
    end

    if isempty(podium_basis)

        if ~isempty(obst)

            error(['Obstacles are configured, but no podium_basis ' ...
                'was supplied.']);

        end

    else

        validateattributes(podium_basis, {'numeric'}, ...
            {'real', 'finite', 'size', [3, 3]});

        % Check orthonormality.
        orthogonalityError = norm( ...
            podium_basis' * podium_basis - eye(3), 'fro');

        if orthogonalityError > 1e-8
            error('podium_basis must be orthonormal.');
        end

        % Check agreement with the surface normal.
        normalizedSurfaceNormal = surface_normal(:) / normalMagnitude;

        if norm(podium_basis(:,3) - normalizedSurfaceNormal) > 1e-8

            error(['podium_basis(:,3) must agree with ' ...
                'surface_normal.']);

        end

    end

    %% Initialize result

    result = struct();

    result.status = 'no_surface_impact';
    result.hit = false;

    result.impact = [];
    result.puckQueryTime = NaN;

    result.collision = [];

    result.obstacleCollision = [];
    result.obstacleBlockedShot = false;

    result.te = [];
    result.ye = [];
    result.ie = [];

    %% Simulate projectile trajectory

    [t, states, te, ye, ie] = trajectory_data_3d( ...
        theta_deg, azimuth_deg, cfg, processed_wind_data, ...
        launch_time, tspan, launcher_position);

    result.te = te;
    result.ye = ye;
    result.ie = ie;

    %% Find first contact with the arena surface

    impact = findProjectileSurfaceImpact( ...
        t, states, surface_point, surface_normal, ...
        projectile_radius);

    result.impact = impact;

    %% Check projectile-obstacle collisions

    if ~isempty(obst)

        obstacleCollision = findProjectileObstacleCollision( ...
            t, states, surface_point, podium_basis, ...
            obst, projectile_radius);

        result.obstacleCollision = obstacleCollision;

        if obstacleCollision.found

            %% Determine whether obstacle collision blocks the shot

            if ~impact.found

                % No podium contact occurred. Any obstacle collision
                % within the simulated trajectory constitutes failure.

                result.obstacleBlockedShot = true;

            else

                % Compare the elapsed times of the two events.

                timeTolerance = 1e-9 * max([ ...
                    1, ...
                    abs(impact.time), ...
                    abs(obstacleCollision.time)]);

                result.obstacleBlockedShot = ...
                    obstacleCollision.time <= ...
                    impact.time + timeTolerance;

            end

            %% Exit if obstacle collision occurred before podium contact

            if result.obstacleBlockedShot

                result.status = 'obstacle_collision';

                return;

            end

        end

    end

    %% Check whether projectile reached the podium

    if ~impact.found
        return;
    end

    %% Query puck positions at the impact time

    puckQueryTime = fire_time + impact.time;

    puckPositions = puck_state_fcn(puckQueryTime);

    if ~isnumeric(puckPositions) || ~isreal(puckPositions) || ...
            ~ismatrix(puckPositions) || ...
            size(puckPositions, 2) ~= 3 || ...
            any(~isfinite(puckPositions(:)))

        error(['puck_state_fcn must return a finite N-by-3 matrix ' ...
               'of world-space puck centre positions.']);

    end

    result.puckQueryTime = puckQueryTime;

    %% Evaluate puck collision

    collision = evaluateShot( ...
        impact.position, puckPositions, ...
        projectile_radius, puck_radius);

    result.collision = collision;

    result.hit = collision.hit;

    result.status = 'evaluated';

end