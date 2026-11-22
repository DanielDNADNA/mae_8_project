% Finds the launch angle for a dragless point projectile launched as a point object
% v0 is initial velocity, x and y are the coordinates of the target
% the projectile is assumed to start from position 0
% theta in radians
function theta = launch_angle(v0, x, y)
    g = 9.8;
    discriminant = 1 - g^2*x^2/v0^4 - 2*g*y/v0^2;
    if discriminant < 0;
        theta = NaN;
        return
    elseif discriminant == 0
        theta = atan(v0^2/(g*x));
        return
    else
        theta1 = atan(v0^2/(g*x) * (1 + sqrt(discriminant)));
        theta2 = atan(v0^2/(g*x) * (1 - sqrt(discriminant)));
        theta = [theta1, theta2];
        return
    end
end



