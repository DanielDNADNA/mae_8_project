function [t, x_pos, y_pos] = trajectory_data_drag(theta, cfg, t_eval)

g = cfg.g;
k = cfg.k;
v0 = cfg.v0;

z0 = [0; 0; v0*cos(theta); v0*sin(theta)];

tMax = max(30, 10*v0/g);

if nargin < 3 || isempty(t_eval)
    tspan = linspace(0, tMax, 1000);
else
    tspan = t_eval(:);
end

options = odeset( ...
    'Events', @ground_event, ...
    'RelTol', 1e-8, ...
    'AbsTol', 1e-10);

[t, z] = ode45( ...
    @(t,z) projectile_ode(t,z,g,k), ...
    tspan, z0, options);

x_pos = z(:,1);
y_pos = z(:,2);

end