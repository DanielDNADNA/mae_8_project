clear; clc; close all;

%% PARAMETERS

arenaR = 10;          % Arena radius (m)

puckR = 0.2;          % Puck radius (m)
dt = 0.01;            % Time step (s)
T = 500;              % Total simulation time (s)

% Initial puck state
pos = [-5; 0];
speed = 4;
theta = deg2rad(27);

vel = speed*[cos(theta); sin(theta)];

%% Fixed Obstacles
obstacles = [
     0    0    1.5;
    -3    4    1.0;
     4   -2    1.2;
     3    5    0.8
];

%% Storage

N = floor(T/dt);

traj = zeros(N,2);

%% FIGURE SETUP

figure;
hold on;
axis equal;

th = linspace(0,2*pi,500);

% Arena boundary
plot(arenaR*cos(th),arenaR*sin(th),'k','LineWidth',2);

% Obstacles
for k = 1:size(obstacles,1)

    x0 = obstacles(k,1);
    y0 = obstacles(k,2);
    r0 = obstacles(k,3);

    fill(x0+r0*cos(th), ...
         y0+r0*sin(th), ...
         [0.7 0.7 0.7], ...
         'EdgeColor','k');
end

%% MAIN SIMULATION

for n = 1:N

    pos_new = pos + vel*dt;

    %% Wall collision

    distCenter = norm(pos_new);

    if distCenter + puckR >= arenaR

        normal = pos_new/distCenter;

        vel = vel - 2*(dot(vel,normal))*normal;

        pos_new = pos + vel*dt;
    end

    %% Obstacle collisions

    for j = 1:size(obstacles,1)

        center = obstacles(j,1:2)';
        rObs = obstacles(j,3);

        dvec = pos_new - center;

        distObs = norm(dvec);

        if distObs <= (rObs + puckR)

            normal = dvec/distObs;

            vel = vel - 2*(dot(vel,normal))*normal;

            overlap = (rObs+puckR) - distObs;

            pos_new = pos_new + normal*overlap;
        end
    end

    pos = pos_new;

    traj(n,:) = pos';
end

%% TRAJECTORY PLOT

plot(traj(:,1),traj(:,2),'b','LineWidth',1)

plot(traj(1,1),traj(1,2),'go','MarkerFaceColor','g')
plot(traj(end,1),traj(end,2),'ro','MarkerFaceColor','r')

title('Stage 4 Scenario B: Single Puck with Fixed Obstacles')
xlabel('x (m)')
ylabel('y (m)')