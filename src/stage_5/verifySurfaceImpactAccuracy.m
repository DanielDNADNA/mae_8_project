function report = verifySurfaceImpactAccuracy()
%VERIFYSURFACEIMPACTACCURACY Benchmark surface-impact interpolation accuracy.
%
% Compares findProjectileSurfaceImpact against a high-accuracy ode45
% reference solution.
%
% The benchmark varies:
%   - Projectile launch elevation
%   - Projectile launch azimuth
%   - Trajectory output sampling interval
%
% For every test case, it measures:
%   - Impact time error
%   - Impact position error
%   - Impact velocity error
%   - Residual distance from the calculated contact surface
%
% The reference solution uses ode45 with tighter tolerances and dense
% output interpolation. It does not use findProjectileSurfaceImpact.
%
% Run from MATLAB with:
%   report = verifySurfaceImpactAccuracy();
%
% Required functions:
%   config_project
%   trajectory_data_3d
%   projectile_ode_3d
%   projectile_events
%   findProjectileSurfaceImpact


    %% Configure project paths

    stage5_dir = fileparts(mfilename('fullpath'));
    src_dir = fileparts(stage5_dir);
    project_root = fileparts(src_dir);

    addpath(genpath(src_dir));

    rehash toolboxcache;


    %% Configure projectile simulation

    cfg = config_project();

    cfg.v0 = 10;
    cfg.use_wind = false;

    % Preserve the project's configured drag coefficient.
    if ~isfield(cfg, 'k')
        error('config_project must define cfg.k.');
    end

    processedWindData = [];

    launchTime = datetime(2025, 11, 18, 12, 0, 0, ...
        'TimeZone', 'America/Los_Angeles');


    %% Configure test geometry

    surfacePoint = [0; 0; 0];
    surfaceNormal = [0; 1; 0];

    projectileRadius = 0.10;

    initialPosition = [0; 5; 0];

    tEnd = 6;
    maxAltitude = 180;


    %% Configure sampling experiments

    % Twelve different projectile launch elevations.
    thetaCases = linspace(0, 65, 12);

    % Different azimuths to vary the three-dimensional trajectories.
    azimuthCases = mod((0:11) * 137.507764, 360);

    % Requested spacing between trajectory output samples.
    sampleSteps = [0.50, 0.25, 0.10, 0.05, 0.02];

    nCases = numel(thetaCases);
    nSteps = numel(sampleSteps);
    nTotal = nCases * nSteps;

    fprintf('\nSurface-impact interpolation benchmark\n');
    fprintf('--------------------------------------\n');
    fprintf('Launch configurations: %d\n', nCases);
    fprintf('Sampling intervals:    %d\n', nSteps);
    fprintf('Total impact estimates: %d\n', nTotal);
    fprintf('Projectile speed:      %.3f m/s\n', cfg.v0);
    fprintf('Drag coefficient:      %.6g\n', cfg.k);
    fprintf('Wind:                  disabled\n\n');

    if cfg.k == 0
        warning(['The drag coefficient is zero. Under constant gravity, ' ...
            'the trajectory is quadratic in time, which cubic Hermite ' ...
            'interpolation can reproduce exactly. The benchmark will ' ...
            'therefore be less informative about interpolation error.']);
    end


    %% Configure high-accuracy reference solver

    referenceOptions = odeset( ...
        'RelTol', 1e-12, ...
        'AbsTol', 1e-13, ...
        'MaxStep', 0.05, ...
        'Events', @(time, state) projectile_events( ...
            time, state, maxAltitude));

    fzeroOptions = optimset( ...
        'TolX', 1e-12, ...
        'Display', 'off');


    %% Preallocate result storage

    caseNumber = zeros(nTotal, 1);

    thetaResults = zeros(nTotal, 1);
    azimuthResults = zeros(nTotal, 1);
    requestedStepResults = zeros(nTotal, 1);
    actualBracketResults = NaN(nTotal, 1);

    found = false(nTotal, 1);

    timeError_ms = NaN(nTotal, 1);
    positionError_mm = NaN(nTotal, 1);
    velocityError_mm_s = NaN(nTotal, 1);
    surfaceResidual_mm = NaN(nTotal, 1);

    details = repmat({'Not evaluated'}, nTotal, 1);


    %% Run benchmark

    row = 0;

    for i = 1:nCases

        thetaDeg = thetaCases(i);
        azimuthDeg = azimuthCases(i);

        %% Construct initial projectile state

        initialVelocity = cfg.v0 * [ ...
            cosd(thetaDeg) * cosd(azimuthDeg); ...
            sind(thetaDeg); ...
            cosd(thetaDeg) * sind(azimuthDeg)];

        initialState = [initialPosition; initialVelocity];

        %% Generate high-accuracy reference trajectory

        odeFunction = @(time, state) projectile_ode_3d( ...
            time, state, cfg, processedWindData, launchTime);

        referenceSolution = ode45( ...
            odeFunction, [0, tEnd], initialState, referenceOptions);

        %% Find reference impact independently

        referenceImpact = getReferenceImpact( ...
            referenceSolution, surfacePoint, surfaceNormal, ...
            projectileRadius, fzeroOptions);

        %% Test different trajectory sampling intervals

        for j = 1:nSteps

            row = row + 1;

            sampleStep = sampleSteps(j);

            caseNumber(row) = i;
            thetaResults(row) = thetaDeg;
            azimuthResults(row) = azimuthDeg;
            requestedStepResults(row) = sampleStep;

            try

                %% Construct sampled trajectory output times

                % Shift the sampling grid between trajectories so that
                % impact does not consistently occur at the same relative
                % location within a sampling interval.

                phase = mod(i * 0.618033988749895, 1) * sampleStep;

                sampleTimes = unique([ ...
                    0, phase:sampleStep:tEnd, tEnd]);


                %% Generate sampled trajectory

                [t, states] = trajectory_data_3d( ...
                    thetaDeg, azimuthDeg, cfg, ...
                    processedWindData, launchTime, ...
                    sampleTimes, initialPosition);


                %% Estimate impact using the Stage 5 helper

                estimatedImpact = findProjectileSurfaceImpact( ...
                    t, states, surfacePoint, surfaceNormal, ...
                    projectileRadius);

                if ~estimatedImpact.found
                    error('No surface impact was detected.');
                end


                %% Calculate impact errors

                timeError = abs( ...
                    estimatedImpact.time - referenceImpact.time);

                positionError = norm( ...
                    estimatedImpact.position - referenceImpact.position);

                velocityError = norm( ...
                    estimatedImpact.velocity - referenceImpact.velocity);

                surfaceResidual = abs(dot( ...
                    estimatedImpact.position - surfacePoint, ...
                    surfaceNormal) - projectileRadius);

                %% Record results

                found(row) = true;

                timeError_ms(row) = timeError * 1000;
                positionError_mm(row) = positionError * 1000;
                velocityError_mm_s(row) = velocityError * 1000;
                surfaceResidual_mm(row) = surfaceResidual * 1000;

                intervalIndex = estimatedImpact.intervalIndex;

                actualBracketResults(row) = ...
                    t(intervalIndex + 1) - t(intervalIndex);

                details{row} = 'Passed';

            catch ME

                details{row} = ME.message;

            end

        end

        fprintf('Completed trajectory %d/%d (elevation %.2f deg)\n', ...
            i, nCases, thetaDeg);

    end


    %% Construct detailed results table

    caseResults = table( ...
        caseNumber, ...
        thetaResults, ...
        azimuthResults, ...
        requestedStepResults, ...
        actualBracketResults, ...
        found, ...
        timeError_ms, ...
        positionError_mm, ...
        velocityError_mm_s, ...
        surfaceResidual_mm, ...
        details, ...
        'VariableNames', { ...
            'Case', ...
            'Elevation_deg', ...
            'Azimuth_deg', ...
            'RequestedStep_s', ...
            'ImpactBracket_s', ...
            'Found', ...
            'TimeError_ms', ...
            'PositionError_mm', ...
            'VelocityError_mm_s', ...
            'SurfaceResidual_mm', ...
            'Details'});


    %% Summarize errors by sampling interval

    successfulCases = zeros(nSteps, 1);

    medianTimeError = NaN(nSteps, 1);
    maxTimeError = NaN(nSteps, 1);

    medianPositionError = NaN(nSteps, 1);
    maxPositionError = NaN(nSteps, 1);

    medianVelocityError = NaN(nSteps, 1);
    maxVelocityError = NaN(nSteps, 1);

    maxSurfaceResidual = NaN(nSteps, 1);

    for j = 1:nSteps

        selected = found & ...
            abs(requestedStepResults - sampleSteps(j)) < 1e-12;

        successfulCases(j) = sum(selected);

        if successfulCases(j) == 0
            continue;
        end

        medianTimeError(j) = median(timeError_ms(selected));
        maxTimeError(j) = max(timeError_ms(selected));

        medianPositionError(j) = median(positionError_mm(selected));
        maxPositionError(j) = max(positionError_mm(selected));

        medianVelocityError(j) = median(velocityError_mm_s(selected));
        maxVelocityError(j) = max(velocityError_mm_s(selected));

        maxSurfaceResidual(j) = max(surfaceResidual_mm(selected));

    end


    %% Construct summary table

    summary = table( ...
        sampleSteps(:), ...
        successfulCases, ...
        medianTimeError, ...
        maxTimeError, ...
        medianPositionError, ...
        maxPositionError, ...
        medianVelocityError, ...
        maxVelocityError, ...
        maxSurfaceResidual, ...
        'VariableNames', { ...
            'OutputStep_s', ...
            'SuccessfulCases', ...
            'MedianTimeError_ms', ...
            'MaxTimeError_ms', ...
            'MedianPositionError_mm', ...
            'MaxPositionError_mm', ...
            'MedianVelocityError_mm_s', ...
            'MaxVelocityError_mm_s', ...
            'MaxSurfaceResidual_mm'});


    %% Display results

    fprintf('\nDetailed impact results\n');
    fprintf('-----------------------\n');

    disp(caseResults);

    fprintf('\nError summary by sampling interval\n');
    fprintf('----------------------------------\n');

    disp(summary);

    nPassed = sum(found);

    fprintf('\n%d/%d impact estimates successfully evaluated.\n', ...
        nPassed, nTotal);

    if nPassed == nTotal

        fprintf('All impact estimates were successfully located.\n');

    else

        warning('verifySurfaceImpactAccuracy:Failures', ...
            '%d impact estimates failed.', nTotal - nPassed);

    end


    %% Check observed convergence

    if nPassed > 0 && ...
            successfulCases(1) > 0 && successfulCases(end) > 0

        coarseError = medianPositionError(1);
        fineError = medianPositionError(end);

        fprintf('\nSampling refinement comparison\n');
        fprintf('------------------------------\n');

        fprintf('Coarsest median position error: %.6g mm\n', coarseError);
        fprintf('Finest median position error:   %.6g mm\n', fineError);

        if fineError < coarseError

            fprintf('Median position error decreased with finer sampling.\n');

        elseif fineError == coarseError

            fprintf('Median position error was unchanged.\n');

        else

            fprintf(['Median position error did not decrease. ' ...
                'Inspect individual cases and numerical tolerances.\n']);

        end

    end


    %% Return report

    report = struct();

    report.caseResults = caseResults;
    report.summary = summary;

    report.totalCases = nTotal;
    report.successfulCases = nPassed;
    report.failedCases = nTotal - nPassed;

    report.dragCoefficient = cfg.k;
    report.windEnabled = cfg.use_wind;

end


function impact = getReferenceImpact( ...
    solution, surfacePoint, surfaceNormal, ...
    projectileRadius, fzeroOptions)
%GETREFERENCEIMPACT Find contact using high-accuracy ode45 dense output.
%
% This function deliberately does not use findProjectileSurfaceImpact.
% Instead, it evaluates the reference ODE solution directly and uses
% fzero to locate the first downward crossing of the contact plane.

    %% Create a dense reference time grid

    referenceTimes = linspace(solution.x(1), solution.x(end), 2001);

    referenceStates = deval(solution, referenceTimes);

    positions = referenceStates(1:3, :).';

    signedGap = (positions - surfacePoint.') * surfaceNormal ...
        - projectileRadius;

    %% Locate first downward crossing

    crossingIndex = find( ...
        signedGap(1:end-1) > 0 & signedGap(2:end) <= 0, ...
        1, 'first');

    if isempty(crossingIndex)

        error(['Reference trajectory did not cross the contact surface. ' ...
            'Increase tEnd or inspect the trajectory configuration.']);

    end

    lowerTime = referenceTimes(crossingIndex);
    upperTime = referenceTimes(crossingIndex + 1);

    %% Refine reference impact time

    referenceTime = fzero( ...
        @(queryTime) referenceGap( ...
            solution, queryTime, surfacePoint, ...
            surfaceNormal, projectileRadius), ...
        [lowerTime, upperTime], fzeroOptions);

    %% Evaluate reference position and velocity

    referenceState = deval(solution, referenceTime);

    impact = struct();

    impact.time = referenceTime;
    impact.position = referenceState(1:3);
    impact.velocity = referenceState(4:6);

end


function gap = referenceGap( ...
    solution, queryTime, surfacePoint, surfaceNormal, projectileRadius)
%REFERENCEGAP Signed projectile-centre separation from contact height.

    state = deval(solution, queryTime);

    gap = dot(state(1:3) - surfacePoint, surfaceNormal) ...
        - projectileRadius;

end