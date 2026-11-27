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
