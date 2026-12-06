%% Statistical Analysis

figure

subplot(2,2,1)
histogram2( ...
    traj(:,1), ...
    traj(:,2), ...
    50, ...
    'DisplayStyle','tile', ...
    'ShowEmptyBins','off');
axis equal
colorbar
title('Position Heat Map')
xlabel('x (m)')
ylabel('y (m)')

subplot(2,2,2)
histogram(traj(:,1),30)
title('X Position Distribution')
xlabel('x (m)')
ylabel('Count')

subplot(2,2,3)
histogram(traj(:,2),30)
title('Y Position Distribution')
xlabel('y (m)')
ylabel('Count')

subplot(2,2,4)
histogram(speedHistory,20)
title('Speed Distribution')
xlabel('Speed (m/s)')
ylabel('Count')

sgtitle('Simulation Statistics')
