
function evaluation = evaluateOccupancyTarget( ...
    candidate, cfg, processed_wind_data, wind_time_origin, ...
    projectile_tspan, launcher_position, ...
    surface_point, surface_normal, projectile_radius, ...
    podium_basis, obstacles, fire_time_range, ...
    nominalFlightTime, arrivalTolerance)
%EVALUATEOCCUPANCYTARGET Calibrate and test one occupancy target.
%
% Steps:
%   1. Select the midpoint of the target's arrival-time window.
%   2. Estimate an initial firing time using nominalFlightTime.
%   3. Calibrate launch angles for the target coordinates.
%   4. Refine firing time to align actual arrival with the window.
%   5. Re-simulate the projectile trajectory.
%   6. Check podium impact and obstacle clearance.
%
% A target is feasible only if the projectile reaches the target
% and does not collide with an obstacle before podium impact.

    %% 1. Validate inputs

    if ~istable(candidate) || height(candidate) ~= 1
        error('candidate must be a one-row table.');
    end

    requiredColumns = { ...
        'U_m', 'V_m', ...
        'ArrivalStart_s', 'ArrivalEnd_s', ...
        'OccupancyProbability'};

    for k = 1:numel(requiredColumns)

        if ~ismember(requiredColumns{k}, ...
                candidate.Properties.VariableNames)

            error('Candidate is missing column %s.', ...
                requiredColumns{k});

        end

    end

    validateattributes(nominalFlightTime, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(arrivalTolerance, {'numeric'}, ...
        {'real','finite','scalar','positive'});

    fire_time_range = fire_time_range(:).';

    %% 2. Initialize evaluation result

    evaluation = struct();

    evaluation.feasible = false;
    evaluation.reason = 'Not evaluated';

    evaluation.target_uv = [candidate.U_m,candidate.V_m];

    evaluation.occupancyProbability = ...
        candidate.OccupancyProbability;

    evaluation.arrivalWindow = [ ...
        candidate.ArrivalStart_s, ...
        candidate.ArrivalEnd_s];

    evaluation.desiredArrivalTime = mean( ...
        evaluation.arrivalWindow);

    evaluation.fireTime = NaN;
    evaluation.actualArrivalTime = NaN;

    evaluation.theta_deg = NaN;
    evaluation.azimuth_deg = NaN;

    evaluation.targetError_m = NaN;

    evaluation.calibration = [];
    evaluation.impact = [];
    evaluation.obstacleCollision = [];

    %% 3. Initial firing-time estimate

    fireTime = ...
        evaluation.desiredArrivalTime-nominalFlightTime;

    maxTimeIterations = 8;

    timeConverged = false;

    %% 4. Calibrate and refine firing time

    try

        for iteration = 1:maxTimeIterations

            if fireTime < fire_time_range(1) || ...
                    fireTime > fire_time_range(2)

                evaluation.reason = ...
                    'Required firing time is outside the allowed interval.';

                return;

            end

            calibration = findArenaCenterLaunchAngles( ...
                cfg, ...
                processed_wind_data, ...
                wind_time_origin, ...
                projectile_tspan, ...
                launcher_position, ...
                surface_point, ...
                surface_normal, ...
                projectile_radius, ...
                podium_basis, ...
                fireTime, ...
                evaluation.target_uv);

            predictedArrivalTime = ...
                fireTime+calibration.impact_time;

            arrivalError = ...
                evaluation.desiredArrivalTime-predictedArrivalTime;

            fprintf(['    Time iteration %d: fire = %.4f s, ' ...
                'arrival error = %.5f s\n'], ...
                iteration,fireTime,arrivalError);

            if abs(arrivalError) <= arrivalTolerance

                timeConverged = true;
                break;

            end

            % Update the firing time while retaining the desired
            % arrival time.
            fireTime = fireTime+arrivalError;

        end

    catch ME

        evaluation.reason = sprintf( ...
            'Trajectory calibration failed: %s',ME.message);

        return;

    end

    if ~timeConverged

        evaluation.reason = sprintf( ...
            'Arrival-time refinement did not converge within %d iterations.', ...
            maxTimeIterations);

        return;

    end

    %% 5. Simulate the final calibrated trajectory

    launchDateTime = ...
        wind_time_origin+seconds(fireTime);

    try

        [t,states] = trajectory_data_3d( ...
            calibration.theta_deg, ...
            calibration.azimuth_deg, ...
            cfg, ...
            processed_wind_data, ...
            launchDateTime, ...
            projectile_tspan, ...
            launcher_position);

        impact = findProjectileSurfaceImpact( ...
            t,states, ...
            surface_point, ...
            surface_normal, ...
            projectile_radius);

    catch ME

        evaluation.reason = sprintf( ...
            'Final projectile simulation failed: %s',ME.message);

        return;

    end

    if ~impact.found

        evaluation.reason = ...
            'Final trajectory did not reach the podium.';

        return;

    end

    %% 6. Verify actual impact position

    targetPosition = calibration.target_position(:);

    impactDisplacement = ...
        impact.position(:)-targetPosition;

    localImpactDisplacement = ...
        podium_basis.'*impactDisplacement;

    targetError = norm(localImpactDisplacement(1:2));

    targetTolerance = 0.01;

    if isfield(cfg,'monteCarlo_calibration_tolerance_m') && ...
            ~isempty(cfg.monteCarlo_calibration_tolerance_m)

        targetTolerance = ...
            cfg.monteCarlo_calibration_tolerance_m;

    end

    if targetError > targetTolerance

        evaluation.reason = sprintf( ...
            'Final impact missed target by %.4f m.',targetError);

        evaluation.targetError_m = targetError;

        return;

    end

    %% 7. Check trajectory against obstacles

    obstacleCollision = findProjectileObstacleCollision( ...
        t, ...
        states, ...
        surface_point, ...
        podium_basis, ...
        obstacles, ...
        projectile_radius);

    %% 8. Store final trajectory results

    actualArrivalTime = fireTime+impact.time;

    evaluation.fireTime = fireTime;

    evaluation.actualArrivalTime = actualArrivalTime;

    evaluation.theta_deg = calibration.theta_deg;

    evaluation.azimuth_deg = calibration.azimuth_deg;

    evaluation.targetError_m = targetError;

    evaluation.calibration = calibration;

    evaluation.impact = impact;

    evaluation.obstacleCollision = obstacleCollision;

    %% 9. Determine whether the target is reachable

    obstacleTimeTolerance = 1e-8;

    if obstacleCollision.found && ...
            obstacleCollision.time < ...
            impact.time-obstacleTimeTolerance

        evaluation.reason = sprintf( ...
            'Blocked by obstacle %d at %.4f s, before podium impact at %.4f s.', ...
            obstacleCollision.obstacleIndex, ...
            obstacleCollision.time, ...
            impact.time);

        return;

    end

    if actualArrivalTime < evaluation.arrivalWindow(1)-arrivalTolerance || ...
            actualArrivalTime > evaluation.arrivalWindow(2)+arrivalTolerance

        evaluation.reason = ...
            'Impact arrival time is outside the candidate window.';

        return;

    end

    %% 10. Mark successful target

    evaluation.feasible = true;

    evaluation.reason = 'Reachable; no obstacle collision before impact.';

end
