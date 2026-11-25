function theta_roots = launch_angle_drag(config)

    g = config.g;
    v0 = config.v0;
    xT = config.x;
    yT = config.y;
    k = config.k;

    % Generate candidate angles
    thetaDeg = config.angleSweep.minDeg : ...
               config.angleSweep.stepDeg : ...
               config.angleSweep.maxDeg;

    thetaSweep = deg2rad(thetaDeg);

    % Evaluate target error at each angle
    errors = nan(size(thetaSweep));

    for i = 1:numel(thetaSweep)

        errors(i) = target_error( ...
            thetaSweep(i), g, v0, xT, yT, k);

    end

    % Plot target error as a function of launch angle
    figure;
    plot(thetaDeg, errors, '.-');
    hold on;
    yline(0, 'k--');

    xlabel('Launch angle (degrees)');
    ylabel('Vertical target error (m)');
    title('Target error versus launch angle');
    grid on;

    % Identify exact sampled roots
    thetaRoots = thetaSweep( ...
        isfinite(errors) & errors == 0);

    % Identify sign-changing intervals and refine roots
    for i = 1:numel(thetaSweep)-1

        if isfinite(errors(i)) && isfinite(errors(i+1))
            
            % check for sign change
            if errors(i) * errors(i+1) < 0

                bracket = [thetaSweep(i), thetaSweep(i+1)];

                thetaRoot = fzero( ...
                    @(theta) target_error(theta, g, v0, xT, yT, k), ...
                    bracket);

                thetaRoots(end+1) = thetaRoot;

            end
        end
    end

    % Sort roots by launch angle
    thetaRoots = sort(thetaRoots);

    % Display results
    if isempty(thetaRoots)
        disp('No launch angles found that reach the target.');
    else
        fprintf('Identified %d launch angle(s):\n', numel(thetaRoots));

        for i = 1:numel(thetaRoots)
            fprintf('Angle %d: %.6f degrees\n', ...
                i, rad2deg(thetaRoots(i)));
        end
    end

end