function theta_roots = launch_angle_drag(config)

    % Generate candidate angles
    thetaDeg = config.angleSweep.minDeg : ...
               config.angleSweep.stepDeg : ...
               config.angleSweep.maxDeg;

    thetaSweep = deg2rad(thetaDeg);

    % Evaluate target error at each angle
    errors = nan(size(thetaSweep));

    for i = 1:numel(thetaSweep)

        errors(i) = target_error( ...
            thetaSweep(i), config);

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
    theta_roots = thetaSweep( ...
        isfinite(errors) & errors == 0);

    for i = 1:numel(thetaSweep)-1

        % Ordinary finite sign change
        if isfinite(errors(i)) && isfinite(errors(i+1))
    
            if errors(i) * errors(i+1) < 0
    
                theta_root = fzero( ...
                    @(theta) target_error(theta, config), ...
                    [thetaSweep(i), thetaSweep(i+1)]);
    
                theta_roots(end+1) = theta_root;
    
            end
    
        % Finite positive error followed by an unreachable trajectory
        elseif isfinite(errors(i)) && ...
               ~isfinite(errors(i+1)) && errors(i) > 0
    
            thetaValid = thetaSweep(i);
            thetaInvalid = thetaSweep(i+1);
            errorValid = errors(i);
    
            % Refine the reachability boundary
            for j = 1:50
    
                thetaMid = (thetaValid + thetaInvalid)/2;
    
                errorMid = target_error(thetaMid, config);
    
                if isfinite(errorMid)
    
                    thetaValid = thetaMid;
                    errorValid = errorMid;
    
                    % Found a negative error; we now have a root bracket
                    if errorMid < 0
                        break
                    end
    
                else
    
                    thetaInvalid = thetaMid;
    
                end
    
            end
    
            % Refine the actual root
            if errorValid < 0
    
                theta_root = fzero( ...
                    @(theta) target_error(theta, config), ...
                    [thetaSweep(i), thetaValid]);
    
                theta_roots(end+1) = theta_root;
    
            end
    
        end
    
    end
    % Sort roots by launch angle
    theta_roots = sort(theta_roots);

    % Display results
    if isempty(theta_roots)
        disp('No launch angles found that reach the target.');
    else
        fprintf('Identified %d launch angle(s):\n', numel(theta_roots));

        for i = 1:numel(theta_roots)
            fprintf('Angle %d: %.6f degrees\n', ...
                i, rad2deg(theta_roots(i)));
        end
    end

end