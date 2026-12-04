function [pos_new,vel] = handleObstacleCollisions( ...
    pos_new,...
    vel,...
    obstacles,...
    puckR)

for j = 1:size(obstacles,1)

    center = obstacles(j,1:2)';

    rObs = obstacles(j,3);

    dvec = pos_new - center;

    distObs = norm(dvec);

    if distObs <= (rObs + puckR)

        normal = dvec/distObs;

        vel = vel ...
            - 2*(dot(vel,normal))*normal;

        overlap = (rObs+puckR) - distObs;

        pos_new = pos_new + normal*overlap;

    end

end

end
