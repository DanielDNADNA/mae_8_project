
function calibration = findArenaCenterLaunchAngles( ...
    cfg, processed_wind_data, wind_time_origin, ...
    projectile_tspan, launcher_position, ...
    surface_point, surface_normal, projectile_radius, ...
    podium_basis, reference_fire_time, target_local_uv)
%FINDARENACENTERLAUNCHANGLES Calibrate a launch toward the arena center.
%
% Uses the actual projectile simulation, including drag and wind, to solve
% for elevation and azimuth such that the projectile's contact position
% coincides with the center of the podium.
%
% The two unknown launch angles are solved using fsolve.
%
% REQUIRED INPUTS:
%   cfg
%       Projectile configuration. Must contain cfg.v0.
%
%   processed_wind_data
%       Processed wind data used by trajectory_data_3d.
%
%   wind_time_origin
%       Datetime corresponding to time zero of the puck simulation.
%
%   projectile_tspan
%       Projectile integration interval, e.g. [0, 10].
%
%   launcher_position
%       Initial projectile position in world coordinates.
%
%   surface_point
%       Point on the podium contact plane, normally its center.
%
%   surface_normal
%       Podium normal pointing toward the launcher.
%
%   projectile_radius
%       Projectile radius.
%
%   podium_basis
%       Orthonormal 3-by-3 basis [ex, ey, n].
%       May be left-handed.
%
% OPTIONAL INPUT:
%   reference_fire_time
%       Fire time, measured relative to the puck simulation start.
%       Defaults to the midpoint of cfg.monteCarlo_fire_time_range.
%
% OUTPUT:
%   calibration.theta_deg
%       Calibrated elevation.
%
%   calibration.azimuth_deg
%       Calibrated azimuth.
%
%   calibration.impact_position
%       Final simulated projectile contact position.
%
%   calibration.residual_m
%       Distance between the impact and arena center in the podium plane.
%
%   calibration.reference_fire_time
%       Firing time used for calibration.
%
% NOTES:
%   - The optimization uses the actual wind and drag model.
%   - The calibration does not check obstacle collisions.
%   - The resulting angles are a starting point for the local Monte Carlo
%     search, not a guarantee that every firing time will land inside.
%   - Requires MATLAB Optimization Toolbox for fsolve.
%
% The solver uses transformed variables to avoid the azimuth becoming
% singular as elevation approaches 90 degrees.


    %% Validate inputs

    if ~isfield(cfg, 'v0')
        error('cfg.v0 is required for launch-angle calibration.');
    end

    validateattributes(cfg.v0, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(projectile_radius, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});

    validateattributes(launcher_position, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_point, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(surface_normal, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 3});

    validateattributes(projectile_tspan, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', 2});

    validateattributes(podium_basis, {'numeric'}, ...
        {'real', 'finite', 'size', [3, 3]});

    if norm(surface_normal) <= eps
        error('surface_normal must be nonzero.');
    end

    if ~isdatetime(wind_time_origin) || ...
            ~isscalar(wind_time_origin) || isnat(wind_time_origin)

        error('wind_time_origin must be a valid datetime.');

    end

    projectile_tspan = projectile_tspan(:).';
    launcher_position = launcher_position(:);
    surface_point = surface_point(:);

    surface_normal = surface_normal(:);
    surface_normal = surface_normal / norm(surface_normal);


    %% Validate podium basis

    orthogonalityError = norm( ...
        podium_basis.' * podium_basis - eye(3), 'fro');

    if orthogonalityError > 1e-8
        error('podium_basis must be orthonormal.');
    end

    if norm(podium_basis(:, 3) - surface_normal) > 1e-8
        error(['podium_basis(:,3) must agree with ' ...
            'surface_normal.']);
    end

    ex = podium_basis(:, 1);
    ey = podium_basis(:, 2);

    %% Validate target coordinates

    % Target coordinates are expressed in the local podium basis:
    % target_local_uv = [u, v].
    %
    % Default [0,0] preserves the original arena-center behavior.

    if nargin < 11 || isempty(target_local_uv)

        target_local_uv = [0,0];

    end

    validateattributes(target_local_uv, {'numeric'}, ...
        {'real','finite','vector','numel',2});

    target_local_uv = target_local_uv(:);


    %% Resolve reference firing time

    if nargin < 10 || isempty(reference_fire_time)

        if ~isfield(cfg, 'monteCarlo_fire_time_range')

            error(['Provide reference_fire_time or define ' ...
                'cfg.monteCarlo_fire_time_range.']);

        end

        referenceFireRange = cfg.monteCarlo_fire_time_range;

        reference_fire_time = mean(referenceFireRange);

    end

    validateattributes(reference_fire_time, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});

    calibrationLaunchTime = ...
        wind_time_origin + seconds(reference_fire_time);


   %% Define the target projectile-center position

    % Convert local podium coordinates into world coordinates.
    %
    % The projectile center must be one projectile radius above the
    % podium plane at contact.

    targetPosition = ...
        surface_point + ...
        target_local_uv(1)*ex + ...
        target_local_uv(2)*ey + ...
        projectile_radius*surface_normal;


    %% Determine a physics-based initial guess

    % Gravity is taken from cfg when available. Otherwise, standard
    % gravitational acceleration is used for the initial guess only.
    % The actual trajectory simulation still uses cfg internally.

    gravity = 9.81;

    gravityFields = {'g', 'gravity', 'g0'};

    for k = 1:numel(gravityFields)

        fieldName = gravityFields{k};

        if isfield(cfg, fieldName) && ...
                isnumeric(cfg.(fieldName)) && ...
                isscalar(cfg.(fieldName)) && ...
                isfinite(cfg.(fieldName)) && ...
                cfg.(fieldName) > 0

            gravity = cfg.(fieldName);
            break;

        end

    end

    % The projectile model launches along world X/Z horizontally and
    % world Y vertically.

    targetDisplacement = targetPosition - launcher_position;

    horizontalDistance = hypot( ...
        targetDisplacement(1), targetDisplacement(3));

    verticalDisplacement = targetDisplacement(2);

    initialAzimuth = atan2d( ...
        targetDisplacement(3), targetDisplacement(1));

    initialAzimuth = mod(initialAzimuth, 360);


    %% Estimate the high-angle vacuum solution

    % This is only an initial guess. fsolve subsequently uses the actual
    % drag-and-wind simulation.

    initialTheta = 70;

    if horizontalDistance > 1e-8

        A = gravity * horizontalDistance^2 / ...
            (2 * cfg.v0^2);

        discriminant = horizontalDistance^2 - ...
            4 * A * (A + verticalDisplacement);

        if A > 1e-12 && discriminant >= 0

            tanThetaHigh = ...
                (horizontalDistance + sqrt(discriminant)) / (2 * A);

            if isfinite(tanThetaHigh) && tanThetaHigh > 0

                initialTheta = atand(tanThetaHigh);

            end

        end

    else

        % If the launcher is directly above the target, the azimuth is
        % indeterminate. The configured override below can specify one.

        initialTheta = 89;

    end


    %% Apply optional initial-guess overrides

    if isfield(cfg, 'monteCarlo_calibration_initial_theta_deg') && ...
            ~isempty(cfg.monteCarlo_calibration_initial_theta_deg)

        initialTheta = ...
            cfg.monteCarlo_calibration_initial_theta_deg;

    end

    if isfield(cfg, 'monteCarlo_calibration_initial_azimuth_deg') && ...
            ~isempty(cfg.monteCarlo_calibration_initial_azimuth_deg)

        initialAzimuth = ...
            cfg.monteCarlo_calibration_initial_azimuth_deg;

    end

    validateattributes(initialTheta, {'numeric'}, ...
        {'real', 'finite', 'scalar', '>=', 0, '<=', 90});

    validateattributes(initialAzimuth, {'numeric'}, ...
        {'real', 'finite', 'scalar'});

    initialAzimuth = mod(initialAzimuth, 360);

    % Avoid the exactly vertical singularity in the angle conversion.

    initialTheta = min(max(initialTheta, 1), 89.5);


    %% Check solver availability

    if exist('fsolve', 'file') == 0

        error(['fsolve was not found. This calibration function ' ...
            'requires MATLAB Optimization Toolbox.']);

    end


    %% Configure fsolve

    solverOptions = optimset( ...
        'Display', 'off', ...
        'TolFun', 1e-7, ...
        'TolX', 1e-7, ...
        'MaxIter', 80, ...
        'MaxFunEvals', 400);


    %% Configure root-finding tolerance

    residualTolerance = 0.01;

    if isfield(cfg, 'monteCarlo_calibration_tolerance_m') && ...
            ~isempty(cfg.monteCarlo_calibration_tolerance_m)

        residualTolerance = ...
            cfg.monteCarlo_calibration_tolerance_m;

    end

    validateattributes(residualTolerance, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'});


    %% Generate a small set of nearby initial guesses

    % The first start is the vacuum high-angle estimate.
    % Other starts provide modest protection against solver convergence
    % problems caused by the drag and wind model.

    seedAngles = [ ...
        initialTheta, initialAzimuth;
        max(1, initialTheta - 4), initialAzimuth;
        min(89.5, initialTheta + 4), initialAzimuth;
        initialTheta, mod(initialAzimuth - 4, 360);
        initialTheta, mod(initialAzimuth + 4, 360)];


    %% Initialize solver bookkeeping

    evaluationCount = 0;

    bestW = [];

    bestResidualNorm = Inf;

    bestExitFlag = -999;

    bestOutput = struct();

    lastSolverError = 'No solver attempt was completed.';


    %% Run the root finder

    for seedIndex = 1:size(seedAngles, 1)

        seedTheta = seedAngles(seedIndex, 1);

        seedAzimuth = seedAngles(seedIndex, 2);

        % Convert elevation/azimuth into the unconstrained variables used
        % by the optimizer.

        w0 = anglesToSolverVariables(seedTheta, seedAzimuth);

        try

            % Evaluate the initial point first. This also verifies that
            % the supplied integration interval contains a surface impact.

            initialResidual = impactResidual(w0);

            if ~all(isfinite(initialResidual))
                error('Initial residual contains non-finite values.');
            end

            [wCandidate, fval, exitflag, output] = ...
                fsolve(@impactResidual, w0, solverOptions);

            candidateResidualNorm = norm(fval);

            if isfinite(candidateResidualNorm) && ...
                    candidateResidualNorm < bestResidualNorm

                bestW = wCandidate;

                bestResidualNorm = candidateResidualNorm;

                bestExitFlag = exitflag;

                bestOutput = output;

            end

            if exitflag > 0 && ...
                    candidateResidualNorm <= residualTolerance

                break;

            end

            if candidateResidualNorm <= residualTolerance
                break;
            end

        catch ME

            lastSolverError = ME.message;

        end

    end


    %% Check whether a usable solution was obtained

    if isempty(bestW)

        error(['Arena-center calibration failed. No usable root ' ...
            'was obtained. Last solver error: %s'], ...
            lastSolverError);

    end

    if bestResidualNorm > residualTolerance

        error(['Arena-center calibration did not converge closely ' ...
            'enough. Best residual was %.6f m; required tolerance ' ...
            'is %.6f m. Last solver error: %s'], ...
            bestResidualNorm, residualTolerance, lastSolverError);

    end


    %% Re-evaluate the final solution

    % This performs one final trajectory simulation and verifies the
    % actual impact returned by findProjectileSurfaceImpact.

    [finalResidual, finalImpact, finalTheta, finalAzimuth] = ...
        evaluateSolverVariables(bestW);

    finalResidualNorm = norm(finalResidual);

    if finalResidualNorm > residualTolerance

        error(['Final calibration verification failed. ' ...
            'Impact residual: %.6f m.'], finalResidualNorm);

    end


    %% Assemble calibration result

    calibration = struct();

    calibration.theta_deg = finalTheta;

    calibration.azimuth_deg = mod(finalAzimuth, 360);

    calibration.impact_position = finalImpact.position(:);

    calibration.impact_time = finalImpact.time;

    calibration.residual_local = finalResidual;

    calibration.residual_m = finalResidualNorm;

    calibration.reference_fire_time = reference_fire_time;

    calibration.target_position = targetPosition;

    calibration.target_local_uv = target_local_uv.';

    calibration.initial_theta_deg = initialTheta;

    calibration.initial_azimuth_deg = initialAzimuth;

    calibration.exitflag = bestExitFlag;

    calibration.solver_output = bestOutput;

    calibration.function_evaluations = evaluationCount;

    calibration.solver = 'fsolve';

    calibration.converged = true;


    %% Display calibration summary

    fprintf('\nTarget launch calibration\n');
    fprintf('-------------------------\n');

    fprintf('Target local position:  [%.3f, %.3f] m\n', ...
        target_local_uv);

    fprintf('Reference firing time: %.3f s\n', ...
        reference_fire_time);

    fprintf('Initial elevation:     %.4f deg\n', ...
        initialTheta);

    fprintf('Initial azimuth:       %.4f deg\n', ...
        initialAzimuth);

    fprintf('Calibrated elevation:  %.4f deg\n', ...
        calibration.theta_deg);

    fprintf('Calibrated azimuth:    %.4f deg\n', ...
        calibration.azimuth_deg);

    fprintf('Impact residual:       %.6f m\n', ...
        calibration.residual_m);

    fprintf('Impact time:           %.4f s\n', ...
        calibration.impact_time);

    fprintf('Function evaluations:  %d\n', ...
        evaluationCount);


    %% Nested objective function

    function residual = impactResidual(w)

        [residual, ~, ~, ~] = evaluateSolverVariables(w);

    end


    %% Evaluate one set of solver variables

    function [residual, impact, thetaDeg, azimuthDeg] = ...
            evaluateSolverVariables(w)

        evaluationCount = evaluationCount + 1;

        [thetaDeg, azimuthDeg] = ...
            solverVariablesToAngles(w, initialAzimuth);

        % Simulate using the actual projectile model.

        [t, states] = trajectory_data_3d( ...
            thetaDeg, azimuthDeg, cfg, ...
            processed_wind_data, calibrationLaunchTime, ...
            projectile_tspan, launcher_position);

        % Find the projectile's first contact with the podium.

        impact = findProjectileSurfaceImpact( ...
            t, states, surface_point, ...
            surface_normal, projectile_radius);

        if ~impact.found

            error(['No podium impact found for theta = %.4f deg, ' ...
                'azimuth = %.4f deg. Check projectile_tspan and ' ...
                'the initial launch estimate.'], ...
                thetaDeg, azimuthDeg);

        end

        % The residual consists of the impact displacement in the two
        % podium tangent directions.

        impactDisplacement = ...
            impact.position(:) - targetPosition;

        residual = [ ...
            dot(impactDisplacement, ex);
            dot(impactDisplacement, ey)];

    end


    %% Convert elevation/azimuth into unconstrained solver variables

    function w = anglesToSolverVariables(thetaDeg, azimuthDeg)

        % q contains the horizontal direction cosines:
        %
        % q(1) = cos(theta)*cos(azimuth)
        % q(2) = cos(theta)*sin(azimuth)
        %
        % The transformation below maps arbitrary w in R^2 into the
        % unit disk, ensuring the decoded elevation remains between
        % zero and 90 degrees.

        q = cosd(thetaDeg) * [ ...
            cosd(azimuthDeg);
            sind(azimuthDeg)];

        qSquared = dot(q, q);

        w = q / sqrt(max(1e-12, 1 - qSquared));

    end


    %% Convert solver variables back into elevation/azimuth

    function [thetaDeg, azimuthDeg] = ...
            solverVariablesToAngles(w, fallbackAzimuth)

        w = w(:);

        q = w / sqrt(1 + dot(w, w));

        horizontalFraction = norm(q);

        horizontalFraction = min(1, max(0, horizontalFraction));

        thetaDeg = acosd(horizontalFraction);

        if horizontalFraction < 1e-10

            % Azimuth has no meaning for a perfectly vertical launch.

            azimuthDeg = fallbackAzimuth;

        else

            azimuthDeg = atan2d(q(2), q(1));

        end

        azimuthDeg = mod(azimuthDeg, 360);

    end

end
