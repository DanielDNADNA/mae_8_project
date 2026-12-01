function plot_trajectory_3d(states)
    % Plots the 3D projectile trajectory.
    %
    % Input:
    %   states - N x 6 matrix:
    %            [x, y, z, vx, vy, vz]
    %
    % Visualization axes:
    %   X = East
    %   Y = North
    %   Z = Up

    if ~isnumeric(states) || size(states, 2) ~= 6
        error('states must be an N x 6 numeric matrix.');
    end

    x = states(:, 1);
    y = states(:, 2);
    z = states(:, 3);

    figure('Name', 'Stage 3 Projectile Trajectory');

    plot3(x, z, y, 'LineWidth', 1.5);
    hold on;

    plot3(x(1), z(1), y(1), 'o', ...
        'MarkerSize', 8, 'MarkerFaceColor', 'g');

    plot3(x(end), z(end), y(end), 's', ...
        'MarkerSize', 8, 'MarkerFaceColor', 'r');

    xlabel('Eastward Position (m)');
    ylabel('Northward Position (m)');
    zlabel('Altitude (m)');

    title('3D Projectile Trajectory');

    legend('Trajectory', 'Launch', 'Final Position', ...
        'Location', 'best');

    grid on;
    axis equal;
    view(3);

end