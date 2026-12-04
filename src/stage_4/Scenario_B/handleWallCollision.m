function [pos_new,vel] = handleWallCollision( ...
    pos,pos_new,vel,arenaR,puckR)

distCenter = norm(pos_new);

if distCenter + puckR >= arenaR

    normal = pos_new/distCenter;

    vel = vel - 2*(dot(vel,normal))*normal;

    pos_new = pos + vel;
    pos_new = pos + vel*(norm(pos_new-pos)/norm(vel));
end
end
