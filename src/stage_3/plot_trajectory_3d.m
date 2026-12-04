function output_path = plot_trajectory_3d(t, states, video_path, filename)
    % Animates and saves the 3D projectile trajectory.
    %
    % Inputs:
    %   t          - Simulation time points
    %   states     - N x 6 state matrix:
    %                [x, y, z, vx, vy, vz]
    %   video_path - Directory for output video
    %   filename   - Output MP4 filename
    %
    % Coordinate convention:
    %   Display X = East
    %   Display Y = North
    %   Display Z = Up

    %% Validate inputs

    t = t(:);

    if ~isnumeric(states) || ~isreal(states) || ...
            size(states, 2) ~= 6 || ...
            size(states, 1) ~= numel(t) || ...
            any(~isfinite(states(:)))
        error('states must be a finite N x 6 matrix matching t.');
    end

    if numel(t) < 2 || any(~isfinite(t)) || any(diff(t) <= 0)
        error('t must contain at least two increasing finite time points.');
    end

    %% Extract positions

    x_pos = states(:, 1);
    y_pos = states(:, 2);
    z_pos = states(:, 3);

    %% Prepare output directory

    if ~exist(video_path, 'dir')
        mkdir(video_path);
    end

    output_path = fullfile(video_path, filename);

    %% Initialize video writer

    video = VideoWriter(output_path, 'MPEG-4');
    video.FrameRate = 30;

    open(video);

    % Ensures the video is closed even if an error occurs.
    video_cleanup = onCleanup(@() close(video));

    %% Initialize figure

    fig = figure('Name', 'Stage 3 Projectile Trajectory');

    ax = axes(fig);

    hold(ax, 'on');
    grid(ax, 'on');
    axis(ax, 'equal');
    view(ax, 3);

    % Account for positive, negative, and zero coordinates.
    xlim(ax, padded_limits(x_pos));
    ylim(ax, padded_limits(z_pos));
    zlim(ax, padded_limits(y_pos));

    xlabel(ax, 'Eastward Position (m)');
    ylabel(ax, 'Northward Position (m)');
    zlabel(ax, 'Altitude (m)');

    title(ax, '3D Projectile Trajectory');

    % Trajectory history.
    trajectory = animatedline(ax, 'LineWidth', 1.5);

    % Projectile marker.
    projectile = plot3(ax, x_pos(1), z_pos(1), y_pos(1), ...
        'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

    % Launch position.
    plot3(ax, x_pos(1), z_pos(1), y_pos(1), ...
        'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');

    %% Animate trajectory

    for i = 1:numel(t)

        addpoints(trajectory, x_pos(i), z_pos(i), y_pos(i));

        set(projectile, ...
            'XData', x_pos(i), ...
            'YData', z_pos(i), ...
            'ZData', y_pos(i));

        title(ax, sprintf('3D Projectile Trajectory (t = %.2f s)', t(i)));

        drawnow;

        frame = getframe(fig);
        writeVideo(video, frame);

    end

    fprintf('Trajectory video saved: %s\n', output_path);

end


function limits = padded_limits(values)

    lower = min(values);
    upper = max(values);

    span = upper - lower;

    if span == 0
        padding = 1;
    else
        padding = 0.05 * span;
    end

    limits = [lower - padding, upper + padding];

end