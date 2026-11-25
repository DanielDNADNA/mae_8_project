% Finds the distance between the y coord of the target and of the projectile at the x coord
% for a given theta. Used for root finding. 

function [err, yAtTarget, tAtTarget] = target_error(theta, cfg)

    g = cfg.g;
    v0 = cfg.v0;
    xT = cfg.xT;
    yT = cfg.yT;
    k = cfg.k;

    % Initial state: [x; y; vx; vy]
    z0 = [0;
          0;
          v0*cos(theta);
          v0*sin(theta)];

    % Maximum integration time (safety limit)
    tMax = max(30, 10*v0/g);

    % Configure numerical solver
    options = odeset( ...
        'Events', @(t,z) projectile_events(t,z,xT), ...
        'RelTol', 1e-8, ...
        'AbsTol', 1e-10);

    % Integrate equations of motion
    % te : time of event, ze : state vector of event, ie : index
    [~,~,te,ze,ie] = ode45( ...
        @(t,z) projectile_ode(t,z,g,k), ...
        [0, tMax], z0, options);

    % Check whether projectile reached target's x-coordinate
    targetIndex = find(ie == 1, 1, 'first');

    if isempty(targetIndex)
        err = NaN;
        yAtTarget = NaN;
        tAtTarget = NaN;
        return
    end

    % Extract projectile position at target's x-coordinate
    yAtTarget = ze(targetIndex, 2);
    tAtTarget = te(targetIndex);

    % Calculate vertical miss distance
    err = yAtTarget - yT;

end


% Equations of motion
function dzdt = projectile_ode(~, z, g, k)

    vx = z(3);
    vy = z(4);

    speed = hypot(vx, vy);

    dzdt = [
        vx;
        vy;
        -k*speed*vx;
        -g-k*speed*vy
    ];

end


% Termination events
function [value, isterminal, direction] = projectile_events(~, z, xT)

    % Event 1: projectile reaches target's horizontal coordinate
    % Event 2: projectile hits the ground while descending

    value = [
        z(1) - xT;
        z(2)
    ];

    isterminal = [1; 1];

    direction = [1; -1];

end