function xyts = puckPositionAtTime(pos, vel, time, ts)    % 4 inputs (wall-hit data + the time(s) to look up), 1 output (xy positions)
% Position of the puck at the time(s) in ts, from the wall-hit data from puck.
ts = ts(:);                                          % puts times in a column
if any(ts < time(1)) || any(ts > time(end))          % stops if any time is outside the simulated run
    error('Time is outside the simulated run. Increase bouncemax.');
end
idx = discretize(ts, time);                          % sorts times into which straight stretch of puck's path each occurred in
xy  = pos(idx,:) + vel(idx,:).*(ts - time(idx));     % position = where that stretch started + velocity * time since it started
end
