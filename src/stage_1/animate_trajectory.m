function animate_trajectory(t, x_pos, y_pos, video_path, filename)

    if ~exist(video_path, 'dir')
        mkdir(video_path);
    end

    outputPath = fullfile(video_path, filename);

    video = VideoWriter(outputPath, 'MPEG-4');
    video.FrameRate = 30;
    open(video);

    figure;
    hold on;
    grid on;
    axis equal;

    xlim([0, max(x_pos)*1.05]);
    ylim([0, max(y_pos)*1.1]);

    xlabel('Horizontal Position (m)');
    ylabel('Vertical Position (m)');
    title('Projectile Trajectory');

    trajectory = animatedline('LineWidth', 1.5);
    projectile = plot(0, 0, 'ro', 'MarkerFaceColor', 'r');

    % Stationary target marker (trajectory endpoint)
    plot(x_pos(end), y_pos(end), 'kx', 'MarkerSize', 10);

    for i = 1:length(t)

        addpoints(trajectory, x_pos(i), y_pos(i));
        set(projectile, 'XData', x_pos(i), 'YData', y_pos(i));

        drawnow;

        frame = getframe(gcf);
        writeVideo(video, frame);

    end

    close(video);

end