clear;
clc;
close all;

cfg = project_config();

%% Parameters

arenaR = cfg.arenaR;
puckR = cfg.puckR;

dt = cfg.dt;
T = cfg.T;

animationSpeed = cfg.animationSpeed;
renderEvery = cfg.renderEvery;

%% Initial Conditions

pos = cfg.initialPos;

speed = cfg.stage4Speed;
theta = cfg.stage4Theta;

vel = speed*[cos(theta); sin(theta)];

%% Obstacles

obstacles = cfg.obstacles;

%% Storage

N = floor(T/dt);

traj = zeros(N,2);
speedHistory = zeros(N,1);

%% Create Figure

graphics = initializeArena( ...
    arenaR,...
    puckR,...
    obstacles,...
    pos,...
    vel);

%% Simulation

lastRenderStep = 0;

for n = 1:N

    previousVel = vel;

    pos_new = pos + vel*dt;

    [pos_new,vel] = handleWallCollision( ...
        pos,...
        pos_new,...
        vel,...
        arenaR,...
        puckR,...
        dt);

    [pos_new,vel] = handleObstacleCollisions( ...
        pos_new,...
        vel,...
        obstacles,...
        puckR);

    pos = pos_new;

    acceleration = (vel-previousVel)/dt;

    traj(n,:) = pos';
    speedHistory(n) = norm(vel);

    if mod(n,renderEvery) == 0 || n == N

        updateVisualization( ...
            graphics,...
            traj,...
            pos,...
            vel,...
            acceleration,...
            n,...
            dt,...
            puckR,...
            arenaR,...
            lastRenderStep);

        drawnow limitrate

        pause((n-lastRenderStep)*dt/animationSpeed)

        lastRenderStep = n;

    end
end

%% Final Marker

plot( ...
    traj(end,1), ...
    traj(end,2), ...
    'ro', ...
    'MarkerFaceColor','r')

%% Verification Plot

figure

plot((1:N)*dt,speedHistory,'LineWidth',1.5)

xlabel('Time (s)')
ylabel('Speed (m/s)')
title('Verification: Speed Conservation')
grid on

fprintf('\nMaximum Speed = %.6f m/s\n',max(speedHistory));
fprintf('Minimum Speed = %.6f m/s\n',min(speedHistory));
fprintf('Speed Variation = %.6e m/s\n', ...
    max(speedHistory)-min(speedHistory));
