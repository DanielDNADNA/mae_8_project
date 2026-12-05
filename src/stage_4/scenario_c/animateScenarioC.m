function output_path = animateScenarioC(S, video_path, filename)
    % Animates the pucks and saves the animation as an MP4, using the same
    % conventions as the Stage 1-3 animations (VideoWriter MPEG-4, one
    % axes, grid on, equal axes, time in the title, the path of one
    % tracked puck drawn with animatedline).
    %
    % Inputs:
    %   S          - simulation from simulateScenarioC
    %   video_path - directory for the output video
    %   filename   - output MP4 filename
    %
    % Settings from S.cfg (config_project):
    %   C_animT       animate the first C_animT seconds
    %   C_animStride  use every C_animStride-th record
    %   C_animView    '2d' podium frame or '3d' Stage 3 world frame
    %   C_animTrack   puck whose path is drawn
    %   C_frameRate   video frame rate
    %   C_puckPolygon points per puck outline
    %   C_plotGrid    points on the podium rim
    %   C_speedRange  colour scale goes to C_speedRange*sigma
    %
    % Pucks are coloured by speed. In '3d' the display axes follow
    % Stage 3: X = East, Y = North, Z = Altitude.

    cfg = S.cfg;
    N = cfg.C_numPucks;
    R = cfg.C_arenaR;
    tEnd = min(cfg.C_animT, S.t(end));
    stride = cfg.C_animStride;
    mode = lower(cfg.C_animView);
    track = cfg.C_animTrack;

    if ~any(strcmp(mode, {'2d', '3d'}))
        error('cfg.C_animView must be ''2d'' or ''3d''.');
    end

    last = find(S.t <= tEnd, 1, 'last');
    frames = 1:stride:last;

    %% Prepare output

    if ~exist(video_path, 'dir')
        mkdir(video_path);
    end

    output_path = fullfile(video_path, filename);

    video = VideoWriter(output_path, 'MPEG-4');
    video.FrameRate = cfg.C_frameRate;
    open(video);

    % Ensures the video is closed even if an error occurs.
    video_cleanup = onCleanup(@() close(video));

    %% Initialize figure

    fig = figure('Name', 'Stage 4C Pucks on a Tilted Podium', 'Color', 'w');
    ax = axes(fig);

    hold(ax, 'on');
    grid(ax, 'on');
    axis(ax, 'equal');

    theta = linspace(0, 2 * pi, cfg.C_plotGrid);
    rim = display_coords(cfg, mode, R * cos(theta), R * sin(theta));

    if strcmp(mode, '2d')
        plot(ax, rim(:, 1), rim(:, 2), 'k', 'LineWidth', 2);
        xlim(ax, padded_limits(rim(:, 1), cfg));
        ylim(ax, padded_limits(rim(:, 2), cfg));
        xlabel(ax, 'Cross-slope Position (m)');
        ylabel(ax, 'Up-slope Position (m)  (bottom = downhill)');
    else
        plot3(ax, rim(:, 1), rim(:, 2), rim(:, 3), 'k', 'LineWidth', 2);
        view(ax, 3);
        xlim(ax, padded_limits(rim(:, 1), cfg));
        ylim(ax, padded_limits(rim(:, 2), cfg));
        zlim(ax, padded_limits(rim(:, 3), cfg));
        xlabel(ax, 'Eastward Position (m)');
        ylabel(ax, 'Northward Position (m)');
        zlabel(ax, 'Altitude (m)');
    end

    % Pucks: one patch, one face per puck, coloured by speed
    nPh = cfg.C_puckPolygon;
    ph = linspace(0, 2 * pi, nPh + 1)';
    ph(end) = [];
    faces = reshape(1:N * nPh, nPh, N)';

    k = frames(1);
    pucks = patch(ax, 'Faces', faces, ...
        'Vertices', puck_vertices(cfg, mode, S.X(k, :), S.Y(k, :), ph), ...
        'FaceVertexCData', S.Sp(k, :)', ...
        'FaceColor', 'flat', 'EdgeColor', 'k');

    colormap(ax, parula);
    sigma = sqrt(mean(S.Sp(:).^2) / 2);
    caxis(ax, [0, cfg.C_speedRange * sigma]);
    cb = colorbar(ax);
    cb.Label.String = 'Speed (m/s)';

    % Path of the tracked puck
    trajectory = animatedline(ax, 'LineWidth', 1.5, 'Color', 'r');
    start = display_coords(cfg, mode, S.X(k, track), S.Y(k, track));

    if strcmp(mode, '2d')
        plot(ax, start(1), start(2), 'go', 'MarkerFaceColor', 'g');
    else
        plot3(ax, start(1), start(2), start(3), 'go', 'MarkerFaceColor', 'g');
    end

    %% Animate

    previous = k;

    for k = frames

        set(pucks, ...
            'Vertices', puck_vertices(cfg, mode, S.X(k, :), S.Y(k, :), ph), ...
            'FaceVertexCData', S.Sp(k, :)');

        steps = previous:k;
        pts = display_coords(cfg, mode, S.X(steps, track), S.Y(steps, track));
        if strcmp(mode, '2d')
            addpoints(trajectory, pts(:, 1), pts(:, 2));
        else
            addpoints(trajectory, pts(:, 1), pts(:, 2), pts(:, 3));
        end
        previous = k;

        title(ax, sprintf(['Stage 4C: %d Pucks on a %g^\\circ Podium ', ...
            '(t = %.2f s)'], N, cfg.C_tiltDeg, S.t(k)));

        drawnow;

        frame = getframe(fig);
        writeVideo(video, frame);

    end

    fprintf('Scenario C video saved: %s\n', output_path);

end


function V = puck_vertices(cfg, mode, xc, yc, ph)
    % Outline points of every puck; column j of the nPh x N grids is puck j.

    xs = xc + cfg.C_puckR * cos(ph);
    ys = yc + cfg.C_puckR * sin(ph);
    V = display_coords(cfg, mode, xs(:), ys(:));

end


function V = display_coords(cfg, mode, x, y)
    % Podium (x, y) -> plotting coordinates.
    %   '2d': [x, y]
    %   '3d': [East, North, Altitude] as in Stage 3

    x = x(:);
    y = y(:);

    if strcmp(mode, '2d')
        V = [x, y];
    else
        W = podiumToWorld(cfg, x, y);
        V = [W(1, :)', W(3, :)', W(2, :)'];
    end

end


function limits = padded_limits(values, cfg)
    % Like padded_limits in Stage 3 (plot_trajectory_3d.m), with the
    % padding fraction cfg.C_axisPad. A flat range (e.g. altitude of an
    % untilted podium) is padded by C_axisPad of the podium diameter.

    lower = min(values);
    upper = max(values);
    span = upper - lower;

    if span == 0
        padding = cfg.C_axisPad * 2 * cfg.C_arenaR;
    else
        padding = cfg.C_axisPad * span;
    end

    limits = [lower - padding, upper + padding];

end
