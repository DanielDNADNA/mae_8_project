% validates whether the ODE solver returns the same solution when given
% the same thetas as found in the analytical

function validation_main()

% Establish paths
thisDir = fileparts(mfilename('fullpath'));
srcDir = fileparts(thisDir);

cfg = config_project();

addpath(thisDir, srcDir, cfg.stage_1, cfg.stage_2);

% Set drag coefficient to zero
cfg.drag = 0;
cfg.k = 0;

% Similarity tolerance (meters)
tolerance = 1e-3;

% Find analytical launch angles
launch_thetas = launch_angle(cfg.v0, cfg.x, cfg.y);

launch_thetas = launch_thetas(isfinite(launch_thetas));

if isempty(launch_thetas)
    disp('No valid launch angles identified.');
    return
end

fprintf('Stage 1 gravity: %.12f\n', 9.8);
fprintf('Stage 2 gravity: %.12f\n', cfg.g);
fprintf('Drag coefficient k: %.12f\n', cfg.k);

% Compare each launch angle
for i = 1:numel(launch_thetas)

    theta = launch_thetas(i);

    fprintf('\nValidation for launch angle %.6f degrees\n', ...
        rad2deg(theta));

    % Stage 1: analytical trajectory
    [t1, x1, y1] = trajectory_data(theta, cfg.v0, cfg.x);

    % Stage 2: numerical trajectory, with k = 0
    [t2, x2, y2] = trajectory_data_drag(theta, cfg, t1);

    % Compare trajectories
    [passed, maxError, rmsError, tCommon, positionError] = ...
        compare_trajectories( ...
        t1, x1, y1, ...
        t2, x2, y2, ...
        tolerance);

    % Plot positional error
    figure;

    plot(tCommon, positionError);
    hold on;
    yline(tolerance, 'r--');

    xlabel('Time (s)');
    ylabel('Positional error (m)');
    title(sprintf('Trajectory similarity: %.4f degrees', ...
        rad2deg(theta)));

    grid on;

    % Print summary
    fprintf('Maximum error: %.8e m\n', maxError);
    fprintf('RMS error: %.8e m\n', rmsError);

    if passed
        disp('VALIDATION PASSED');
    else
        disp('VALIDATION FAILED');
    end

end

end