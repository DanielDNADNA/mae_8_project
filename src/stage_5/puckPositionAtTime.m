% Taken from stage 4a. 
% Reason why taken, not integrated : contributor did not match the function name
% with the file name after being reminded to do so. 
% Assigned output to xy not xyts within function, did not fix when told of error

function xyts = puckPositionAtTime(pos, vel, time, ts)
% Position of the puck at arbitrary times, using wall-collision data.

ts = ts(:);
time = time(:);

if any(ts < time(1)) || any(ts > time(end))
    error('Time is outside the simulated run. Increase bouncemax.');
end

idx = discretize(ts, time);

xyts = pos(idx,:) + vel(idx,:) .* (ts - time(idx));

end