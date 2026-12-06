
function calibration = findPuckInterceptionAngles( ...
    cfg, processed_wind_data, wind_time_origin, ...
    projectile_tspan, launcher_position, ...
    surface_point, surface_normal, projectile_radius, ...
    podium_basis, puck_state_fcn, reference_fire_time, ...
    initial_theta_deg, initial_azimuth_deg)
%FINDPUCKINTERCEPTIONANGLES Find launch angles that intercept a moving puck.
%
% Uses fsolve and the actual projectile simulation, including drag and
% wind, to find elevation and azimuth angles that bring the projectile
% to the puck's predicted position at the time of projectile impact.
%
% The puck position is evaluated at:
%
%   reference_fire_time + projectile_impact_time
%
% The optimization minimizes the two-dimensional podium-plane separation
% between the projectile center and puck center.
%
% INPUTS:
%   cfg
%   processed_wind_data
%   wind_time_origin
%   projectile_tspan
%   launcher_position
%   surface_point
%   surface_normal
%   projectile_radius
%   podium_basis
%   puck_state_fcn
%   reference_fire_time
%   initial_theta_deg
%   initial_azimuth_deg
%
% OUTPUT:
%   calibration
%       theta_deg
%       azimuth_deg
%       impact_position
%       puck_position
%       impact_time
%       puck_query_time
%       residual_local
%       residual_m
%       reference_fire_time
%       exitflag
%       solver_output
%       function_evaluations
%
% NOTES:
%   - This implementation expects exactly one puck, as in Scenario A.
%   - Puck interception is solved in the podium tangent plane.
%   - The projectile and puck have different radii, so their centers
%     do not need to have the same normal coordinate.
%   - Obstacles are not included in the root-finding objective.
%   - Requires MATLAB Optimization Toolbox.


    %% 1. Validate inputs

    if ~isdatetime(wind_time_origin) || ...
            ~isscalar(wind_time_origin) || isnat(wind_time_origin)

        error('wind_time_origin must be a valid datetime.');

    end

    validateattributes(reference_fire_time, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});

    validateattributes(initial_theta_deg, {'numeric'}, ...
        {'real', 'finite', 'scalar', '>=', 0, '<=', 90});

    validateattributes(initial_azimuth_deg, {'numeric'}, ...
        {'real', 'finite', 'scalar'});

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

    if ~isa(puck_state_fcn, 'function_handle')
        error('puck_state_fcn must be a function handle.');
    end

    if norm(surface_normal) <= eps
        error('surface_normal must be nonzero.');
    end

    projectile_tspan = projectile_tspan(:).';
    launcher_position = launcher_position(:);
    surface_point = surface_point(:);

    surface_normal = surface_normal(:);
    surface_normal = surface_normal / norm(surface_normal);

    initial_azimuth_deg = mod(initial_azimuth_deg, 360);


    %% 2. Validate podium basis

    orthogonalityError = norm( ...
        podium_basis.' * podium_basis - eye(3), 'fro');

    if orthogonalityError > 1e-8
        error('podium_basis must be orthonormal.');
    end

    if norm(podium_basis(:,3) - surface_normal) > 1e-8
        error(['podium_basis(:,3) must agree with ' ...
            'surface_normal.']);
    end

    % The basis may be left-handed. Do not enforce determinant +1.

    ex = podium_basis(:,1);
    ey = podium_basis(:,2);


    %% 3. Configure calibration timing

    calibrationLaunchTime = ...
        wind_time_origin + seconds(reference_fire_time);


    %% 4. Configure solver

    if exist('fsolve', 'file') == 0
        error(['fsolve was not found. This function requires ' ...
            'MATLAB Optimization Toolbox.']);
    end

    solverOptions = optimset( ...
        'Display', 'off', ...
        'TolFun', 1e-7, ...
        'TolX', 1e-7, ...
        'MaxIter', 100, ...
        'MaxFunEvals', 800);

    residualTolerance = 0.01;

    if isfield(cfg, 'monteCarlo_calibration_tolerance_m') && ...
            ~isempty(cfg.monteCarlo_calibration_tolerance_m)

        residualTolerance = ...
            cfg.monteCarlo_calibration_tolerance_m;

    end


    %% 5. Generate initial guesses

    % The center-aiming solution is the primary starting point.
    % Additional starting points help avoid local convergence problems.

    seedOffsets = [
         0,   0;
        -2,   0;
         2,   0;
        -5,   0;
         5,   0;
         0,  -5;
         0,   5;
         0, -10;
         0,  10;
        -5,  -5;
         5,   5
    ];

    seedAngles = zeros(size(seedOffsets));

    seedAngles(:,1) = initial_theta_deg + seedOffsets(:,1);

    seedAngles(:,2) = initial_azimuth_deg + seedOffsets(:,2);

    seedAngles(:,1) = min(max(seedAngles(:,1), 0.5), 89.5);

    seedAngles(:,2) = mod(seedAngles(:,2), 360);


    %% 6. Initialize solver bookkeeping

    evaluationCount = 0;

    bestW = [];

    bestResidualNorm = Inf;

    bestExitFlag = -999;

    bestOutput = struct();

    lastSolverError = 'No solver attempt was completed.';


    %% 7. Run root-finding attempts

    for seedIndex = 1:size(seedAngles,1)

        seedTheta = seedAngles(seedIndex,1);

        seedAzimuth = seedAngles(seedIndex,2);

        w0 = anglesToSolverVariables( ...
            seedTheta, seedAzimuth);

        try

            % Verify that the initial guess generates a usable trajectory.

            initialResidual = objective(w0);

            if ~all(isfinite(initialResidual))
                error('Initial residual is non-finite.');
            end

            [wCandidate, ~, exitflag, output] = ...
                fsolve(@objective, w0, solverOptions);

            [candidateResidual, ~, ~, ~, ~, ~] = ...
                evaluateVariables(wCandidate);

            candidateResidualNorm = norm(candidateResidual);

            if isfinite(candidateResidualNorm) && ...
                    candidateResidualNorm < bestResidualNorm

                bestW = wCandidate;

                bestResidualNorm = candidateResidualNorm;

                bestExitFlag = exitflag;

                bestOutput = output;

            end

            if candidateResidualNorm <= residualTolerance
                break;
            end

        catch ME

            lastSolverError = ME.message;

        end

    end


    %% 8. Check solver result

    if isempty(bestW)

        error(['Puck-interception calibration failed. ' ...
            'No usable root was obtained. Last error: %s'], ...
            lastSolverError);

    end

    if bestResidualNorm > residualTolerance

        error(['Puck-interception calibration did not converge. ' ...
            'Best residual: %.6f m; required tolerance: %.6f m. ' ...
            'Last error: %s'], ...
            bestResidualNorm, residualTolerance, lastSolverError);

    end


    %% 9. Verify final solution

    [finalResidual, finalImpact, finalTheta, finalAzimuth, ...
        finalPuckPosition, finalPuckQueryTime] = ...
        evaluateVariables(bestW);

    finalResidualNorm = norm(finalResidual);

    if finalResidualNorm > residualTolerance

        error(['Final interception verification failed. ' ...
            'Residual: %.6f m.'], finalResidualNorm);

    end


    %% 10. Assemble calibration result

    calibration = struct();

    calibration.theta_deg = finalTheta;

    calibration.azimuth_deg = mod(finalAzimuth, 360);

    calibration.impact_position = finalImpact.position(:);

    calibration.puck_position = finalPuckPosition(:);

    calibration.impact_time = finalImpact.time;

    calibration.puck_query_time = finalPuckQueryTime;

    calibration.residual_local = finalResidual;

    calibration.residual_m = finalResidualNorm;

    calibration.reference_fire_time = reference_fire_time;

    calibration.exitflag = bestExitFlag;

    calibration.solver_output = bestOutput;

    calibration.function_evaluations = evaluationCount;

    calibration.solver = 'fsolve';

    calibration.converged = true;


    %% 11. Display calibration summary

    fprintf('\nMoving-puck interception calibration\n');
    fprintf('------------------------------------\n');

    fprintf('Reference firing time: %.3f s\n', ...
        reference_fire_time);

    fprintf('Initial elevation:     %.4f deg\n', ...
        initial_theta_deg);

    fprintf('Initial azimuth:       %.4f deg\n', ...
        initial_azimuth_deg);

    fprintf('Calibrated elevation:  %.4f deg\n', ...
        calibration.theta_deg);

    fprintf('Calibrated azimuth:    %.4f deg\n', ...
        calibration.azimuth_deg);

    fprintf('Projectile impact time: %.4f s\n', ...
        calibration.impact_time);

    fprintf('Puck query time:       %.4f s\n', ...
        calibration.puck_query_time);

    fprintf('Impact-puck separation: %.6f m\n', ...
        calibration.residual_m);

    fprintf('Function evaluations:  %d\n', ...
        evaluationCount);


    %% Nested objective function

    function residual = objective(w)

        [residual, ~, ~, ~, ~, ~] = ...
            evaluateVariables(w);

    end


    %% Evaluate one candidate elevation/azimuth pair

    function [residual, impact, thetaDeg, azimuthDeg, ...
            puckPosition, puckQueryTime] = evaluateVariables(w)

        evaluationCount = evaluationCount + 1;

        [thetaDeg, azimuthDeg] = ...
            solverVariablesToAngles(w, initial_azimuth_deg);

        % Simulate projectile using actual drag and wind.

        [t, states] = trajectory_data_3d( ...
            thetaDeg, azimuthDeg, cfg, ...
            processed_wind_data, calibrationLaunchTime, ...
            projectile_tspan, launcher_position);

        % Find first contact with podium surface.

        impact = findProjectileSurfaceImpact( ...
            t, states, surface_point, ...
            surface_normal, projectile_radius);

        if ~impact.found

            error(['No surface impact for theta %.4f deg, ' ...
                'azimuth %.4f deg.'], ...
                thetaDeg, azimuthDeg);

        end

        % Query the puck at the actual future impact time.

        puckQueryTime = reference_fire_time + impact.time;

        puckCenters = puck_state_fcn(puckQueryTime);

        if isempty(puckCenters)
            error('Puck state callback returned no puck positions.');
        end

        if numel(puckCenters) ~= 3

            error(['This calibration currently expects exactly ' ...
                'one puck. Received %d position values.'], ...
                numel(puckCenters));

        end

        puckPosition = reshape(puckCenters, 3, 1);

        % Compare projectile and puck centres in the podium tangent plane.
        % Their normal coordinates differ because their radii differ.

        displacement = impact.position(:) - puckPosition;

        residual = [
            dot(displacement, ex);
            dot(displacement, ey)
        ];

    end


    %% Convert elevation/azimuth into solver variables

    function w = anglesToSolverVariables(thetaDeg, azimuthDeg)

        q = cosd(thetaDeg) * [
            cosd(azimuthDeg);
            sind(azimuthDeg)
        ];

        w = q / sqrt(max(1e-12, 1 - dot(q,q)));

    end


    %% Convert solver variables back into elevation/azimuth

    function [thetaDeg, azimuthDeg] = ...
            solverVariablesToAngles(w, fallbackAzimuth)

        w = w(:);

        q = w / sqrt(1 + dot(w,w));

        horizontalFraction = min(1, norm(q));

        thetaDeg = acosd(horizontalFraction);

        if horizontalFraction < 1e-10

            azimuthDeg = fallbackAzimuth;

        else

            azimuthDeg = atan2d(q(2), q(1));

        end

        azimuthDeg = mod(azimuthDeg, 360);

    end

end
