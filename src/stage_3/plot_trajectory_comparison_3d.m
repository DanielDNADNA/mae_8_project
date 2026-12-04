function output_path = plot_trajectory_comparison_3d( ...
    t, states, reference_states, reference_label, video_path, filename)

    % Animates and saves a comparison between two 3D trajectories.
    %
    % State ordering:
    %   [x, y, z, vx, vy, vz]
    %
    % Display axes:
    %   X = East
    %   Y = North
    %   Z = Up

    %% Validate inputs

    t = t(:);

    if size(states, 2) ~= 6 || ...
            ~isequal(size(states), size(reference_states)) || ...
            size(states, 1) ~= numel(t)
        error('Trajectory states must be matching N x 6 matrices.');
    end

    if numel(t) < 2 || any(~isfinite(t)) || any(diff(t) <= 0)
        error('Time vector must contain increasing finite values.');
    end

    if any(~isfinite(states(:))) || ...
            any(~isfinite(reference_states(:)))
        error('Trajectory states must be finite.');
    end

    %% Extract coordinates

    x = states(:, 1);
    y = states(:, 2);
    z = states(:, 3);

    ref_x = reference_states(:, 1);
    ref_y = reference_states(:, 2);
    ref_z = reference_states(:, 3);

    %% Prepare output directory

    if ~exist(video_path, 'dir')
        mkdir(video_path);
    end

    output_path = fullfile(video_path, filename);

    %% Initialize video

    video = VideoWriter(output_path, 'MPEG-4');
    video.FrameRate = 30;
    open(video);

    video_cleanup = onCleanup(@() close(video));

    %% Initialize figure

    fig = figure('Name', 'Trajectory Comparison');
    ax = axes(fig);

    hold(ax, 'on');
    grid(ax, 'on');
    axis(ax, 'equal');
    view(ax, 3);

    % Set limits using both trajectories.
    xlim(ax, padded_limits([x; ref_x]));
    ylim(ax, padded_limits([z; ref_z]));
    zlim(ax, padded_limits([y; ref_y]));

    xlabel(ax, 'Eastward Position (m)');
    ylabel(ax, 'Northward Position (m)');
    zlabel(ax, 'Altitude (m)');

    title(ax, ['Stage 3 vs ', reference_label]);

    %% Initialize trajectory lines and markers

    stage3_line = animatedline(ax, 'LineWidth', 1.5);
    reference_line = animatedline(ax, 'LineWidth', 1.5);

    stage3_marker = plot3(ax, x(1), z(1), y(1), ...
        'o', 'MarkerSize', 8);

    reference_marker = plot3(ax, ref_x(1), ref_z(1), ref_y(1), ...
        's', 'MarkerSize', 8);

    legend(ax, [stage3_line, reference_line], ...
        {'Stage 3', reference_label}, 'Location', 'best');

    %% Animate both trajectories

    for i = 1:numel(t)

        addpoints(stage3_line, x(i), z(i), y(i));

        addpoints(reference_line, ref_x(i), ref_z(i), ref_y(i));

        set(stage3_marker, ...
            'XData', x(i), ...
            'YData', z(i), ...
            'ZData', y(i));

        set(reference_marker, ...
            'XData', ref_x(i), ...
            'YData', ref_z(i), ...
            'ZData', ref_y(i));

        title(ax, sprintf('Stage 3 vs %s (t = %.2f s)', ...
            reference_label, t(i)));

        drawnow;

        frame = getframe(fig);
        writeVideo(video, frame);

    end

    % Close the video writer.
    clear video_cleanup;

    close(fig);

    fprintf('Comparison video saved: %s\n', output_path);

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