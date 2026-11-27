function [passed, maxError, rmsError, tCommon, positionError] = ...
    compare_trajectories(t1, x1, y1, t2, x2, y2, tolerance)

% Ensure column vectors
t1 = t1(:);
x1 = x1(:);
y1 = y1(:);

t2 = t2(:);
x2 = x2(:);
y2 = y2(:);

% Validate input dimensions
if numel(t1) ~= numel(x1) || numel(t1) ~= numel(y1) || ...
        numel(t2) ~= numel(x2) || numel(t2) ~= numel(y2)

    error('Time and position arrays must have matching lengths.');

end

% Find overlapping time interval
tStart = max(t1(1), t2(1));
tEnd = min(t1(end), t2(end));

if tEnd <= tStart
    error('Trajectories have no overlapping time interval.');
end

% Construct common time grid from both simulations
tCommon = unique([
    t1(t1 >= tStart & t1 <= tEnd);
    t2(t2 >= tStart & t2 <= tEnd);
    tStart;
    tEnd
    ]);

% Interpolate both trajectories onto common time grid
x1Common = interp1(t1, x1, tCommon, 'pchip');
y1Common = interp1(t1, y1, tCommon, 'pchip');

x2Common = interp1(t2, x2, tCommon, 'pchip');
y2Common = interp1(t2, y2, tCommon, 'pchip');

% Calculate Euclidean positional error
positionError = hypot( ...
    x1Common - x2Common, ...
    y1Common - y2Common);

% Error statistics
maxError = max(positionError);
rmsError = sqrt(mean(positionError.^2));

% Determine whether trajectories satisfy tolerance
passed = maxError <= tolerance;

% Display results
fprintf('Maximum positional error: %.8e m\n', maxError);
fprintf('RMS positional error: %.8e m\n', rmsError);
fprintf('Allowable error: %.8e m\n', tolerance);

if passed
    disp('Similarity test PASSED.');
else
    disp('Similarity test FAILED.');
end

end