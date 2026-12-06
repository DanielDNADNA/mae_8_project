% Taken from stage_4a
% Reason why taken, not integrated : contributor did not change the function name to match the file name
% after being reminded to do so

function [Pos, Vel, Time] = puck(radiusa, radiusp, p0, v0vec, bouncemax)     % p0 = starting position ([x0 0]). v0vec = velocity vector (v0*[cos(radian0) sin(radian0)]). bouncemax = # of collisions.
% Elastic bounces of a disk (radius radiusp) in a circular arena (radius radiusa).
% Pos = puck-center positions at each collision, Vel = velocity just after,
% Time = time of each collision. Row 1 is the starting state.
bounce = radiusa - radiusp;                          % limit radius for puck center. puck's edge touches the wall when its center is this far from the arena's center.
p = p0(:)'; v = v0vec(:)'; t = 0;                    % p = current position. v = current velocity. t = time. p and v are put together as 1 row of #s.
Pos = zeros(bouncemax+1, 2); Vel = Pos; Time = zeros(bouncemax+1, 1);   % preallocation: tables of 0s to fill in later. Vel + Pos are same size, Time is one column. 1st row is for starting values.
Pos(1,:) = p; Vel(1,:) = v;                          % writes starting values into 1st row
for k = 1:bouncemax                                  % starts loop for each bounce up to bouncemax
    b  = dot(p, v);                                  % dot product of position + velocity. > 0 moving outward, < 0 moving inward, 0 moving sideways.
    c  = dot(p, p) - bounce^2;                       % (distance from center)^2 - (limit radius)^2. negative while puck's center is inside, 0 when on the limit.
    s2 = dot(v, v);                                  % dot product of velocity with itself = speed squared.
    timew = (-b + sqrt(b^2 - s2*c))/s2;              % time until puck touches wall. time until |p + v*t| = bounce.
    p  = p + v*timew;                                % makes puck move in straight line to the wall
    t  = t + timew;                                  % adds travel time to clock (making sure it consistently progresses)
    p  = p*(bounce/norm(p));                         % gets rid of drift. individually negligible, but it adds up w/ so many bounces.
    n  = p/norm(p);                                  % finds direction of arrow from center of arena pointing to puck center (length 1)
    v  = v - 2*dot(v, n)*n;                          % the bouncing of the puck. dot(v, n)*n = how fast puck goes into wall as a vector. subtracting it 2 times removes the puck going into the wall + pushes the puck the opposite way.
    Pos(k+1,:) = p; Vel(k+1,:) = v; Time(k+1) = t;   % after each bounce, writes down puck's location, its velocity, and the time
end                                                  % ends for loop
end                                                  % ends function
