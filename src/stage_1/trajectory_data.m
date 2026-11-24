% Takes a theta, initial velocity, and the coords of the target
% same assumptions as launch_angle.m
% theta is in radians
% returns the arrays of time, x, and y describing the trajectory

function [t, x_pos, y_pos] = trajectory_data(theta, v0, x_T)

    g = 9.8;

    t_T = x_T/(v0*cos(theta));
    t = linspace(0, t_T, 200);

    x_pos = v0*cos(theta).*t;
    y_pos = v0*sin(theta).*t - 0.5*g.*t.^2;

end
