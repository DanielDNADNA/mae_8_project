% Takes a theta, initial velocity, and the coords of the target
% animates the motion of the projectile until it hits the target
% same assumptions as launch_angle.m

function animate_trajectory(theta, v0, x_T, y_T)
    g = 9.8;

    % When impacting the target
    t_T = x_T/(v0 * cos(theta));
    t = linspace(0, t_T, 200);

    % Analytical trajectory
    x_pos = v0*cos(theta).*t;
    y_pos = v0*sin(theta).*t - 0.5*g.*t.^2;

    % Initialize figure
    figure;
    hold on;
    grid on;
    axis equal;
    xlim([0, max(x_pos)*1.05]);
    ylim([0, max(y_pos)*1.1]);

    xlabel('Horizontal Position (m)');
    ylabel('Vertical Position (m)');
    title('Projectile Trajectory');

    % Initialize animated objects
    trajectory = animatedline('LineWidth', 1.5);
    projectile = plot(0, 0, 'ro', 'MarkerFaceColor', 'r');

    % Animation loop
    for i = 1:length(t)
        addpoints(trajectory, x_pos(i), y_pos(i));
        set(projectile, 'XData', x_pos(i), 'YData', y_pos(i));
        drawnow;
        pause(0.01);
    end

    hold off;
end
