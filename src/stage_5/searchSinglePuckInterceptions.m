
function search = searchSinglePuckInterceptions( ...
    cfg, processed_wind_data, wind_time_origin, ...
    projectile_tspan, launcher_position, ...
    surface_point, surface_normal, projectile_radius, ...
    podium_basis, puck_state_fcn, puck_radius, ...
    fire_times, initial_theta_deg, initial_azimuth_deg, obstacles)
%SEARCHSCENARIOAINTERCEPTIONS
% Find and forward-validate moving-puck interceptions for Scenario A.
%
% For every candidate firing time:
%   1. Predict the future puck position.
%   2. Solve for projectile launch angles.
%   3. Independently simulate the projectile.
%   4. Evaluate the physical projectile-puck collision.
%
% The previous successful solution is used as the next initial guess.

    %% 1. Validate inputs

    validateattributes(fire_times, {'numeric'}, ...
        {'real','finite','vector','nonnegative'});

    if isempty(fire_times)
        error('At least one candidate firing time is required.');
    end

    if ~isa(puck_state_fcn,'function_handle')
        error('puck_state_fcn must be a function handle.');
    end

    fire_times = unique(fire_times(:),'sorted');

    n = numel(fire_times);

    %% 2. Initialize result storage

    calibrations = cell(n,1);
    shotResults = cell(n,1);

    theta = nan(n,1);
    azimuth = nan(n,1);

    impactTime = nan(n,1);
    solverResidual = nan(n,1);

    centerDistance = nan(n,1);
    clearance = nan(n,1);

    calibrated = false(n,1);
    forwardValidated = false(n,1);
    hit = false(n,1);

    status = strings(n,1);
    errors = strings(n,1);

    % Continue from the previous successful, forward-validated shot.
    seedTheta = initial_theta_deg;
    seedAzimuth = initial_azimuth_deg;

    %% 3. Search candidate firing times
    
    fprintf('Candidate firing times: %d\n',n);

    for k = 1:n

        fireTime = fire_times(k);

        fprintf('\nCandidate %d/%d: firing time %.3f s\n', ...
            k,n,fireTime);

        try

            %% 3A. Solve moving-puck interception

            calibration = findPuckInterceptionAngles( ...
                cfg, ...
                processed_wind_data, ...
                wind_time_origin, ...
                projectile_tspan, ...
                launcher_position, ...
                surface_point, ...
                surface_normal, ...
                projectile_radius, ...
                podium_basis, ...
                puck_state_fcn, ...
                fireTime, ...
                seedTheta, ...
                seedAzimuth);

            calibrations{k} = calibration;

            calibrated(k) = true;

            theta(k) = calibration.theta_deg;
            azimuth(k) = calibration.azimuth_deg;

            impactTime(k) = calibration.impact_time;

            solverResidual(k) = calibration.residual_m;

       
            %% 3B. Forward-simulate the candidate shot

            launchTime = wind_time_origin + seconds(fireTime);

            shot = simulateAndEvaluateShot( ...
                calibration.theta_deg, ...
                calibration.azimuth_deg, ...
                cfg, ...
                processed_wind_data, ...
                launchTime, ...
                projectile_tspan, ...
                launcher_position, ...
                surface_point, ...
                surface_normal, ...
                projectile_radius, ...
                puck_radius, ...
                fireTime, ...
                puck_state_fcn, ...
                podium_basis, ...
                obstacles);

            % Retain the complete forward simulation result.
            shotResults{k} = shot;

            % Record the evaluator's outcome.
            status(k) = string(shot.status);


            %% 3C. Calculate actual three-dimensional clearance

            if strcmp(shot.status,'evaluated')

                forwardValidated(k) = true;

                centers = puck_state_fcn(shot.puckQueryTime);

                impactPosition = shot.impact.position(:).';

                distances = vecnorm( ...
                    centers-impactPosition,2,2);

                centerDistance(k) = min(distances);

                clearance(k) = centerDistance(k) - ...
                    (projectile_radius+puck_radius);

                hit(k) = shot.hit;

            end

            %% 3D. Report candidate result

            if hit(k)

                fprintf('FORWARD-VALIDATED HIT\n');

                fprintf('  Elevation: %.5f deg\n',theta(k));
                fprintf('  Azimuth: %.5f deg\n',azimuth(k));

                fprintf('  Projectile impact time: %.5f s\n', ...
                    impactTime(k));

                fprintf('  Solver residual: %.8f m\n', ...
                    solverResidual(k));

                fprintf('  3D center distance: %.6f m\n', ...
                    centerDistance(k));

                fprintf('  Collision clearance: %.6f m\n', ...
                    clearance(k));

                % Use this solution as the next initial guess.
                seedTheta = theta(k);
                seedAzimuth = azimuth(k);

            else

                fprintf('No validated hit.\n');
                fprintf('  Status: %s\n',status(k));

                if forwardValidated(k)

                    fprintf('  3D center distance: %.6f m\n', ...
                        centerDistance(k));

                    fprintf('  Collision clearance: %.6f m\n', ...
                        clearance(k));

                end

            end

        catch ME

            errors(k) = string(ME.message);

            status(k) = "error";

            fprintf('Candidate failed: %s\n',ME.message);

        end

    end

    %% 4. Create results table

    resultsTable = table( ...
        fire_times, ...
        theta, ...
        azimuth, ...
        impactTime, ...
        solverResidual, ...
        centerDistance, ...
        clearance, ...
        calibrated, ...
        forwardValidated, ...
        hit, ...
        status, ...
        errors, ...
        'VariableNames',{ ...
            'FireTime_s', ...
            'Elevation_deg', ...
            'Azimuth_deg', ...
            'ImpactTime_s', ...
            'SolverResidual_m', ...
            'CenterDistance_m', ...
            'Clearance_m', ...
            'Calibrated', ...
            'ForwardValidated', ...
            'Hit', ...
            'Status', ...
            'Error'});

    
    %% 5. Select representative nominal interception

    successfulIndices = find(hit);

    if isempty(successfulIndices)

        representativeIndex = NaN;

        fprintf('\nNo forward-validated interceptions found.\n');

    else

        % Select the successful firing time closest to the midpoint
        % of the tested firing-time interval.

        referenceFireTime = mean(fire_times);

        [~,localIndex] = min(abs( ...
            fire_times(successfulIndices)-referenceFireTime));

        representativeIndex = successfulIndices(localIndex);

        fprintf('\nRepresentative nominal interception\n');
        fprintf('-----------------------------------\n');

        fprintf('Firing time: %.4f s\n', ...
            fire_times(representativeIndex));

        fprintf('Elevation: %.4f deg\n', ...
            theta(representativeIndex));

        fprintf('Azimuth: %.4f deg\n', ...
            azimuth(representativeIndex));

        fprintf('Clearance: %.6f m\n', ...
            clearance(representativeIndex));

    end

    
    %% 6. Package results

    search = struct();

    search.results = resultsTable;

    search.calibrations = calibrations;
    search.shotResults = shotResults;

    search.representativeIndex = representativeIndex;

    search.numCandidates = n;
    search.numCalibrated = sum(calibrated);

    search.numForwardValidated = sum(forwardValidated);
    search.numSuccessfulHits = sum(hit);

    if search.numForwardValidated > 0

        search.hitFraction = ...
            search.numSuccessfulHits/search.numForwardValidated;

    else

        search.hitFraction = NaN;

    end

    if ~isnan(representativeIndex)

        search.representativeCalibration = ...
            calibrations{representativeIndex};

        search.representativeShot = ...
            shotResults{representativeIndex};

    else

        search.representativeCalibration = [];
        search.representativeShot = [];

    end

    fprintf('\nSearch summary\n');
    fprintf('--------------\n');

    fprintf('Candidates: %d\n',n);
    fprintf('Successful calibration solves: %d\n',sum(calibrated));

    fprintf('Forward-validated shots: %d\n', ...
        sum(forwardValidated));

    fprintf('Validated hits: %d\n',sum(hit));

    fprintf('Hit fraction among validated shots: %.4f\n', ...
        search.hitFraction);


end
