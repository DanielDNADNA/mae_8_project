speedHistory(n) = norm(vel);

figure
plot((1:N)*dt,speedHistory,'LineWidth',1.5)
xlabel('Time (s)')
ylabel('Speed (m/s)')
title('Verification: Speed Conservation')
grid on

% Because all collisions were modeled as perfectly elastic and no dissipative forces were included,
% the puck speed should remain constant. The speed history remained approximately 4 m/s throughout the 500 s simulation,
% confirming conservation of kinetic energy and correct collision implementation.
