function xy = sampleUniformTime(pos, vel, time, timesamp)   % defines function. 4 inputs, 1 output (xy values)
% Positions at equally spaced times (not at collisions), so histograms
% measure how long the puck spends in each place.
ts = linspace(0, time(end), timesamp+1);            % evenly spaces times. if puck spends double amount of time in area x, it gets twice as many samples.
ts = ts(1:end-1)';                                  % makes column of sample times. gets rid of last time (very end of the run).
xy = puckPositionAtTime(pos, vel, time, ts);        % finds where puck is at each time sample
end
