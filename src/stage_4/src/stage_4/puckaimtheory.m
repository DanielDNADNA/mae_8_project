function [d, F] = puckTheory(x0, radian0, radiusa, radiusp, binEdges)
% d = closest the puck gets to the center.
% F = fraction of the time the puck is closer to the center than each distance in binEdges.
bounce = radiusa - radiusp;                          % limit radius for puck center
d = x0*abs(sin(radian0));                            % shortest distance of arena's center to puck's line of travel.
F = sqrt(max(binEdges.^2 - d^2, 0))/sqrt(bounce^2 - d^2);   % theory CDF: probability puck is closer to center than each distance. max(...,0) makes F = 0 for distances less than d.
F = min(F, 1);                                       % F = 1 for distances beyond the limit radius
end
