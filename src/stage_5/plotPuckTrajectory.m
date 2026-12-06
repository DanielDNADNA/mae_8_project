function fig = plotPuckTrajectory(puckPos, puckVel, arenaRadius, puckRadius)
% Plot puck trajectory, colored by velocity magnitude.
%
% puckPos     - Positions at initial state and wall collisions [m]
% puckVel     - Velocities immediately after each collision [m/s]
% arenaRadius - Physical arena radius [m]
% puckRadius  - Puck radius [m]

%% Validate inputs

validateattributes(puckPos, {'numeric'}, ...
    {'real', 'finite', '2d', 'ncols', 2, 'nonempty'});

validateattributes(puckVel, {'numeric'}, ...
    {'real', 'finite', 'size', size(puckPos)});

validateattributes(arenaRadius, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'});

validateattributes(puckRadius, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive', '<', arenaRadius});

nSegments = size(puckPos, 1) - 1;

if nSegments < 1
    error('At least one wall collision is required for plotting.');
end

%% Calculate speed along each segment

segmentSpeed = vecnorm(puckVel(1:end-1, :), 2, 2);

speedMin = min(segmentSpeed);
speedMax = max(segmentSpeed);
speedMean = mean(segmentSpeed);

relativeVariation = (speedMax - speedMin) / max(speedMean, eps);

%% Define color mapping

nColors = 256;
cmap = parula(nColors);

% Expand the color range slightly for visibility.
% If speed is effectively constant, use a 1%% range around its mean.
if relativeVariation < 1e-6

    margin = 0.01 * max(speedMean, 1e-6);
    colorLimits = [speedMean - margin, speedMean + margin];

else

    margin = 0.1 * (speedMax - speedMin);
    colorLimits = [max(0, speedMin - margin), speedMax + margin];

end

%% Generate arena boundaries

theta = linspace(0, 2*pi, 300);

physicalX = arenaRadius * cos(theta);
physicalY = arenaRadius * sin(theta);

centerLimit = arenaRadius - puckRadius;

centerX = centerLimit * cos(theta);
centerY = centerLimit * sin(theta);

%% Plot

fig = figure('Name', 'Scenario A - Puck Trajectory');
ax = axes(fig);

hold(ax, 'on');

% Arena boundary
plot(ax, physicalX, physicalY, ...
    'k-', 'LineWidth', 1.5, ...
    'DisplayName', 'Arena wall');

% Puck-center boundary
plot(ax, centerX, centerY, ...
    'k--', 'LineWidth', 1, ...
    'DisplayName', 'Puck-center boundary');

% Trajectory, colored by speed
for k = 1:nSegments

    normalizedSpeed = ...
        (segmentSpeed(k) - colorLimits(1)) / ...
        diff(colorLimits);

    colorIndex = 1 + round(normalizedSpeed * (nColors - 1));
    colorIndex = max(1, min(nColors, colorIndex));

    if k == 1
        displayName = 'Trajectory (colored by speed)';
    else
        displayName = 'none';
    end

    plot(ax, ...
        puckPos(k:k+1, 1), ...
        puckPos(k:k+1, 2), ...
        'Color', cmap(colorIndex, :), ...
        'LineWidth', 1.5, ...
        'DisplayName', displayName);

end

% Collision locations
plot(ax, puckPos(2:end, 1), puckPos(2:end, 2), ...
    '.', 'Color', [0.85 0.3 0.2], ...
    'MarkerSize', 8, ...
    'DisplayName', 'Wall collisions');

% Initial position
plot(ax, puckPos(1,1), puckPos(1,2), ...
    'go', 'MarkerFaceColor', 'g', ...
    'MarkerSize', 8, ...
    'DisplayName', 'Initial position');

% Final position
plot(ax, puckPos(end,1), puckPos(end,2), ...
    'ms', 'MarkerFaceColor', 'm', ...
    'MarkerSize', 7, ...
    'DisplayName', 'Final position');

%% Formatting

colormap(ax, cmap);
clim(ax, colorLimits);

cb = colorbar(ax);
cb.Label.String = 'Speed magnitude (m/s)';

axis(ax, 'equal');

padding = 0.08 * arenaRadius;

xlim(ax, [-arenaRadius-padding, arenaRadius+padding]);
ylim(ax, [-arenaRadius-padding, arenaRadius+padding]);

xlabel(ax, 'Local x position (m)');
ylabel(ax, 'Local z position (m)');

title(ax, 'Scenario A: Puck Trajectory and Speed');

legend(ax, 'Location', 'best');
grid(ax, 'on');
box(ax, 'on');

hold(ax, 'off');

%% Report speed conservation

fprintf('\nPuck speed statistics:\n');
fprintf('  Minimum: %.10f m/s\n', speedMin);
fprintf('  Maximum: %.10f m/s\n', speedMax);
fprintf('  Mean:    %.10f m/s\n', speedMean);
fprintf('  Relative variation: %.6e %%\n', ...
    100 * relativeVariation);

end