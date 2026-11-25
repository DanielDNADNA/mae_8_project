# simulates the trajectory of a baseball under a certain amount of drag
# takes in the theta that the root finder searched

function [t, x_pos, y_pos] = trajectory_data_drag(theta)

    g = cfg.g;
    k = cfg.k;
    v0 = cfg.v0;

    z0 = [0; 0; v0*cos(theta); v0*sin(theta)];

    tMax = max(30, 10*v0/g);

    options = odeset( ...
        'Events', @ground_event, ...
        'RelTol', 1e-8, ...
        'AbsTol', 1e-10);

    [t, z] = ode45( ...
        @(t,z) projectile_ode(t,z,g,k), ...
        [0, tMax], z0, options);

    x_pos = z(:,1);
    y_pos = z(:,2);
end