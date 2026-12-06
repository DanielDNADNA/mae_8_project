%% Stage 5 Results Visualization
%
% Run after stage_5_main.m.
%
% Required workspace variables:
%   results
%   cfg
%   puckPos
%   launcher_position
%   surface_point
%   surface_normal
%   podium_basis
%
% Produces:
%   1. 3D scene visualization
%   2. Podium-local top-down visualization
%   3. Monte Carlo nearest-puck-clearance heatmap


%% 1. Validate workspace

requiredVariables = {
    'results'
    'cfg'
    'puckPos'
    'launcher_position'
    'surface_point'
    'surface_normal'
    'podium_basis'
    'puckStartPos'
    'puckEndPos'
};

for i = 1:numel(requiredVariables)

    if ~exist(requiredVariables{i}, 'var')
        error('Required workspace variable "%s" is missing.', ...
            requiredVariables{i});
    end

end

fprintf('\nPreparing Stage 5 visualizations...\n');


%% 2. Extract podium geometry

if ~isequal(size(podium_basis), [3 3])
    error('podium_basis must be a 3-by-3 matrix.');
end

ex = podium_basis(:,1);
ey = podium_basis(:,2);
n  = podium_basis(:,3);

surfacePoint = surface_point(:);
surfaceNormal = surface_normal(:);

arenaCenter = cfg.arena_center(:);
arenaRadius = cfg.arena_rad;

% Ensure that the basis and surface geometry agree.
if norm(n - surfaceNormal) > 1e-8
    error('podium_basis normal does not match surface_normal.');
end

if norm(arenaCenter - surfacePoint) > 1e-8
    error('arena center and surface point do not match.');
end

fprintf('Podium basis extracted.\n');


%% 3. Extract impact positions

if ~isfield(results, 'impact_positions')
    error('results.impact_positions is missing.');
end

[impactPositions, impactHits] = ...
    s5_extractImpactPositions(results.impact_positions);

% Remove shots that did not produce a valid surface impact.
validImpact = all(isfinite(impactPositions), 2);

impactPositions = impactPositions(validImpact,:);
impactHits = impactHits(validImpact);

fprintf('Recorded valid impact positions: %d\n', ...
    size(impactPositions,1));


%% 4. Extract Monte Carlo clearance data

% Use the per-attempt results to calculate the mean nearest-puck
% clearance for each launch configuration.
%
% Positive clearance = miss.
% Zero clearance     = contact.
% Negative clearance = geometric overlap.
%
% Only valid trajectories contribute to this heatmap.

if ~isfield(results, 'shot_results') || ...
        ~istable(results.shot_results)

    error('results.shot_results must be a table.');

end

T = results.shot_results;

requiredColumns = {
    'Elevation_deg'
    'Azimuth_deg'
    'ValidTrajectory'
    'NearestClearance_m'
};

if ~all(ismember(requiredColumns, T.Properties.VariableNames))

    error('results.shot_results is missing required clearance columns.');

end

% Sort angle coordinates for MATLAB plotting.
% The calibration angle was inserted into the grid and may disrupt
% the original ordering.

thetaValues = sort(results.theta_values(:));

azimuthValues = sort(mod(results.azimuth_values(:), 360)).';

nTheta = numel(thetaValues);
nAzimuth = numel(azimuthValues);

% Select valid trajectories with finite clearance measurements.
validMask = T.ValidTrajectory & ...
    isfinite(T.NearestClearance_m);

% Match each recorded angle to its corresponding grid index.
[~, thetaIndex] = ismember( ...
    T.Elevation_deg(validMask), thetaValues);

[~, azimuthIndex] = ismember( ...
    T.Azimuth_deg(validMask), azimuthValues);

clearanceValues = T.NearestClearance_m(validMask);

% Discard any samples that do not match the supplied angle grid.
matchedMask = thetaIndex > 0 & azimuthIndex > 0;

thetaIndex = thetaIndex(matchedMask);
azimuthIndex = azimuthIndex(matchedMask);
clearanceValues = clearanceValues(matchedMask);

% Initialize the grids.
% NaN means that no valid sample was collected for that configuration.
clearanceGrid = NaN(nTheta, nAzimuth);
sampleCountGrid = zeros(nTheta, nAzimuth);

% Calculate mean clearance and sample count for each configuration.
if ~isempty(clearanceValues)

    clearanceGrid = accumarray( ...
        [thetaIndex, azimuthIndex], ...
        clearanceValues, ...
        [nTheta, nAzimuth], ...
        @mean, NaN);

    sampleCountGrid = accumarray( ...
        [thetaIndex, azimuthIndex], ...
        1, ...
        [nTheta, nAzimuth], ...
        @sum, 0);

end

fprintf('\nClearance heatmap data\n');
fprintf('----------------------\n');

fprintf('Valid trajectories: %d\n', ...
    nnz(T.ValidTrajectory));

fprintf('Valid trajectories with finite clearance: %d\n', ...
    numel(clearanceValues));

fprintf('Configurations with clearance data: %d / %d\n', ...
    nnz(sampleCountGrid), numel(sampleCountGrid));

%% 5. Generate arena surface

nAngular = 100;
nRadial = 35;

phi = linspace(0, 2*pi, nAngular);
radius = linspace(0, arenaRadius, nRadial);

[Phi, R] = meshgrid(phi, radius);

U = R .* cos(Phi);
V = R .* sin(Phi);

% Map local podium coordinates into world coordinates.
%
% For the flat podium:
%   local u -> world X
%   local v -> world Z
%   podium normal -> world Y

arenaWorld = ...
    arenaCenter.' + ...
    U(:) * ex.' + ...
    V(:) * ey.';

Xarena = reshape(arenaWorld(:,1), size(U));
Yarena = reshape(arenaWorld(:,2), size(U));
Zarena = reshape(arenaWorld(:,3), size(U));


%% 6. Figure 1: 3D scene

fig3d = figure( ...
    'Name', 'Stage 5: 3D Scene', ...
    'Color', 'w');

ax3d = axes(fig3d);

hold(ax3d, 'on');
grid(ax3d, 'on');


%% 6A. Podium surface

hPodium = surf(ax3d, ...
    Xarena, Yarena, Zarena, ...
    'FaceColor', [0.80 0.84 0.90], ...
    'FaceAlpha', 0.40, ...
    'EdgeColor', 'none');


%% 6B. Arena boundary

boundaryPhi = linspace(0, 2*pi, 200);

boundaryLocal = [
    arenaRadius*cos(boundaryPhi(:)), ...
    arenaRadius*sin(boundaryPhi(:))
];

boundaryWorld = ...
    arenaCenter.' + ...
    boundaryLocal(:,1)*ex.' + ...
    boundaryLocal(:,2)*ey.';

hBoundary = plot3(ax3d, ...
    boundaryWorld(:,1), ...
    boundaryWorld(:,2), ...
    boundaryWorld(:,3), ...
    'k-', ...
    'LineWidth', 1.8);


%% 6C. Obstacles: finite cylinders

hObstacle = gobjects(0);

if isfield(cfg, 'obst') && ~isempty(cfg.obst)

    obstacleColors = lines(size(cfg.obst,1));

    obstaclePhi = linspace(0, 2*pi, 60);

    for i = 1:size(cfg.obst,1)

        u0 = cfg.obst(i,1);
        v0 = cfg.obst(i,2);
        r0 = cfg.obst(i,3);
        h0 = cfg.obst(i,4);

        % Two cylinder levels: base and top.
        [ObstaclePhi, HeightFraction] = ...
            meshgrid(obstaclePhi, [0 1]);

        obstacleU = u0 + r0*cos(ObstaclePhi);
        obstacleV = v0 + r0*sin(ObstaclePhi);
        obstacleH = h0*HeightFraction;

        % Transform cylinder surface into world coordinates.
        obstacleWorld = ...
            arenaCenter.' + ...
            obstacleU(:)*ex.' + ...
            obstacleV(:)*ey.' + ...
            obstacleH(:)*n.';

        Xobs = reshape(obstacleWorld(:,1), ...
            size(obstacleU));

        Yobs = reshape(obstacleWorld(:,2), ...
            size(obstacleU));

        Zobs = reshape(obstacleWorld(:,3), ...
            size(obstacleU));

        % Draw cylinder sides.
        obstacleSurface = surf(ax3d, ...
            Xobs, Yobs, Zobs, ...
            'FaceColor', obstacleColors(i,:), ...
            'FaceAlpha', 0.90, ...
            'EdgeColor', [0.25 0.25 0.25], ...
            'LineWidth', 0.4);

        % Keep only the first obstacle in the legend.
        if i == 1
            hObstacle = obstacleSurface;
        else
            set(obstacleSurface, 'HandleVisibility', 'off');
        end

        % Draw the top cap.
        patch(ax3d, ...
            Xobs(2,:), ...
            Yobs(2,:), ...
            Zobs(2,:), ...
            obstacleColors(i,:), ...
            'EdgeColor', [0.25 0.25 0.25], ...
            'HandleVisibility', 'off');

    end
end


%% 6D. Puck trajectory

% Transform puck centers from local podium coordinates into world space.
%
% puckPos contains local [u,v] coordinates.
% The puck center is one puck radius above the podium surface.

puckWorld = ...
    arenaCenter.' + ...
    puckPos(:,1)*ex.' + ...
    puckPos(:,2)*ey.' + ...
    cfg.puck_rad*n.';

hPuckPath = plot3(ax3d, ...
    puckWorld(:,1), ...
    puckWorld(:,2), ...
    puckWorld(:,3), ...
    'b-', ...
    'LineWidth', 1.8);


%% 6E. Initial and final puck positions

puckStartWorld = ...
    arenaCenter.' + ...
    puckStartPos(:,1)*ex.' + ...
    puckStartPos(:,2)*ey.' + ...
    cfg.puck_rad*n.';

puckEndWorld = ...
    arenaCenter.' + ...
    puckEndPos(:,1)*ex.' + ...
    puckEndPos(:,2)*ey.' + ...
    cfg.puck_rad*n.';

hPuckStart = plot3(ax3d, ...
    puckStartWorld(:,1), ...
    puckStartWorld(:,2), ...
    puckStartWorld(:,3), ...
    'bo', ...
    'MarkerFaceColor', 'b', ...
    'MarkerSize', 6);

hPuckEnd = plot3(ax3d, ...
    puckEndWorld(:,1), ...
    puckEndWorld(:,2), ...
    puckEndWorld(:,3), ...
    'bs', ...
    'MarkerFaceColor', 'b', ...
    'MarkerSize', 6);


%% 6F. Launcher

hLauncher = plot3(ax3d, ...
    launcher_position(1), ...
    launcher_position(2), ...
    launcher_position(3), ...
    'kp', ...
    'MarkerFaceColor', 'y', ...
    'MarkerSize', 13);


%% 6G. Projectile impact positions

hHits = gobjects(0);
hMisses = gobjects(0);

if ~isempty(impactPositions)

    hitMask = impactHits;
    missMask = ~hitMask;

    if any(hitMask)

        hHits = scatter3(ax3d, ...
            impactPositions(hitMask,1), ...
            impactPositions(hitMask,2), ...
            impactPositions(hitMask,3), ...
            35, ...
            'g', ...
            'filled');

    end

    if any(missMask)

        hMisses = scatter3(ax3d, ...
            impactPositions(missMask,1), ...
            impactPositions(missMask,2), ...
            impactPositions(missMask,3), ...
            25, ...
            'r', ...
            'filled');

    end

end


%% 6H. Configure 3D axes and camera

xlabel(ax3d, 'World X (m)');
ylabel(ax3d, 'World Y (m)');
zlabel(ax3d, 'World Z (m)');

title(ax3d, 'Stage 5: Projectile and Puck Scene');

axis(ax3d, 'equal');
axis(ax3d, 'tight');
axis(ax3d, 'vis3d');

% Set the camera's vertical direction to the podium normal.
%
% For the current flat podium, this means world Y is visually upward.
% This also remains correct for a tilted podium.

view(ax3d, 35, 25);
camup(ax3d, n.');

camtarget(ax3d, arenaCenter.');

rotate3d(fig3d, 'on');


%% 6I. Explicit 3D legend

legendHandles = gobjects(0,1);
legendLabels = {};

legendHandles(end+1,1) = hPodium;
legendLabels{end+1} = 'Podium';

legendHandles(end+1,1) = hBoundary;
legendLabels{end+1} = 'Arena boundary';

if ~isempty(hObstacle)

    legendHandles(end+1,1) = hObstacle;
    legendLabels{end+1} = 'Obstacles';

end

legendHandles(end+1,1) = hPuckPath;
legendLabels{end+1} = 'Puck trajectory';

legendHandles(end+1,1) = hPuckStart;
legendLabels{end+1} = 'Initial puck position';

legendHandles(end+1,1) = hPuckEnd;
legendLabels{end+1} = 'Final puck position';

legendHandles(end+1,1) = hLauncher;
legendLabels{end+1} = 'Launcher';

if ~isempty(hHits)

    legendHandles(end+1,1) = hHits;
    legendLabels{end+1} = 'Successful impacts';

end

if ~isempty(hMisses)

    legendHandles(end+1,1) = hMisses;
    legendLabels{end+1} = 'Missed impacts';

end

legend(ax3d, legendHandles, legendLabels, ...
    'Location', 'best');

hold(ax3d, 'off');


%% 7. Figure 2: Podium-local top-down view

figTop = figure( ...
    'Name', 'Stage 5: Podium Top View', ...
    'Color', 'w');

axTop = axes(figTop);

hold(axTop, 'on');
grid(axTop, 'on');
axis(axTop, 'equal');


%% 7A. Arena boundary

hTopBoundary = plot(axTop, ...
    arenaRadius*cos(boundaryPhi), ...
    arenaRadius*sin(boundaryPhi), ...
    'k-', ...
    'LineWidth', 1.8);


%% 7B. Obstacle footprints

hTopObstacle = gobjects(0);

if isfield(cfg, 'obst') && ~isempty(cfg.obst)

    obstacleColors = lines(size(cfg.obst,1));

    for i = 1:size(cfg.obst,1)

        u0 = cfg.obst(i,1);
        v0 = cfg.obst(i,2);
        r0 = cfg.obst(i,3);

        obstacleRectangle = rectangle(axTop, ...
            'Position', [u0-r0, v0-r0, 2*r0, 2*r0], ...
            'Curvature', [1 1], ...
            'EdgeColor', obstacleColors(i,:), ...
            'LineWidth', 1.5);

        if i == 1
            hTopObstacle = obstacleRectangle;
        else
            set(obstacleRectangle, ...
                'HandleVisibility', 'off');
        end

        plot(axTop, u0, v0, '.', ...
            'Color', obstacleColors(i,:), ...
            'MarkerSize', 12, ...
            'HandleVisibility', 'off');

    end
end


%% 7C. Puck trajectories and endpoints

hTopPuckPath = plot(axTop, ...
    puckPos(:,1), puckPos(:,2), ...
    'b-', ...
    'LineWidth', 1.2);

hTopPuckStart = plot(axTop, ...
    puckStartPos(:,1), puckStartPos(:,2), ...
    'bo', ...
    'MarkerFaceColor', 'b', ...
    'MarkerSize', 6);

hTopPuckEnd = plot(axTop, ...
    puckEndPos(:,1), puckEndPos(:,2), ...
    'bs', ...
    'MarkerFaceColor', 'b', ...
    'MarkerSize', 6);


%% 7D. Launcher projected into podium coordinates

launcherRelative = ...
    launcher_position(:) - surfacePoint;

launcherU = dot(launcherRelative, ex);
launcherV = dot(launcherRelative, ey);

hTopLauncher = plot(axTop, ...
    launcherU, launcherV, ...
    'kp', ...
    'MarkerFaceColor', 'y', ...
    'MarkerSize', 13);


%% 7E. Impact positions projected into podium coordinates

hTopHits = gobjects(0);
hTopMisses = gobjects(0);

if ~isempty(impactPositions)

    impactRelative = ...
        impactPositions - surfacePoint.';

    impactU = impactRelative * ex;
    impactV = impactRelative * ey;

    hitMask = impactHits;
    missMask = ~hitMask;

    if any(hitMask)

        hTopHits = scatter(axTop, ...
            impactU(hitMask), ...
            impactV(hitMask), ...
            35, ...
            'g', ...
            'filled');

    end

    if any(missMask)

        hTopMisses = scatter(axTop, ...
            impactU(missMask), ...
            impactV(missMask), ...
            25, ...
            'r', ...
            'filled');

    end

end


%% 7F. Configure top-down axes

xlabel(axTop, 'Podium local u (m)');
ylabel(axTop, 'Podium local v (m)');

title(axTop, 'Stage 5: Podium-Local View');

xlim(axTop, [-arenaRadius-1, arenaRadius+1]);
ylim(axTop, [-arenaRadius-1, arenaRadius+1]);


%% 7G. Explicit top-down legend

topLegendHandles = gobjects(0,1);
topLegendLabels = {};

topLegendHandles(end+1,1) = hTopBoundary;
topLegendLabels{end+1} = 'Arena boundary';

% Use a proxy plot handle for obstacles.
% MATLAB may reject rectangle objects as legend entries.
if isfield(cfg, 'obst') && ~isempty(cfg.obst)

    obstacleColors = lines(size(cfg.obst,1));

    hTopObstacleLegend = plot(axTop, NaN, NaN, 'o', ...
        'Color', obstacleColors(1,:), ...
        'MarkerFaceColor', obstacleColors(1,:), ...
        'MarkerSize', 7);

    topLegendHandles(end+1,1) = hTopObstacleLegend;
    topLegendLabels{end+1} = 'Obstacles';

end

topLegendHandles(end+1,1) = hTopPuckPath;
topLegendLabels{end+1} = 'Puck trajectory';

topLegendHandles(end+1,1) = hTopPuckStart;
topLegendLabels{end+1} = 'Initial puck position';

topLegendHandles(end+1,1) = hTopPuckEnd;
topLegendLabels{end+1} = 'Final puck position';

topLegendHandles(end+1,1) = hTopLauncher;
topLegendLabels{end+1} = 'Launcher projection';

if ~isempty(hTopHits)

    topLegendHandles(end+1,1) = hTopHits;
    topLegendLabels{end+1} = 'Successful impacts';

end

if ~isempty(hTopMisses)

    topLegendHandles(end+1,1) = hTopMisses;
    topLegendLabels{end+1} = 'Missed impacts';

end

legend(axTop, topLegendHandles, topLegendLabels, ...
    'Location', 'bestoutside');

hold(axTop, 'off');


%% 8. Figure 3: Mean nearest-puck clearance

figHeat = figure( ...
    'Name', 'Stage 5: Nearest-Puck Clearance', ...
    'Color', 'w');

axHeat = axes(figHeat);

hold(axHeat, 'on');

% Plot mean clearance for each launch configuration.
hClearance = imagesc(axHeat, ...
    azimuthValues, ...
    thetaValues, ...
    clearanceGrid);

set(axHeat, 'YDir', 'normal');

% Make configurations without samples transparent.
% Their background will appear gray rather than being mistaken for zero.
set(hClearance, ...
    'AlphaData', double(isfinite(clearanceGrid)));

set(axHeat, 'Color', [0.85 0.85 0.85]);

xlabel(axHeat, 'Launch azimuth (degrees)');
ylabel(axHeat, 'Launch elevation (degrees)');

title(axHeat, 'Mean Nearest-Puck Clearance');

cb = colorbar(axHeat);
cb.Label.String = 'Mean nearest-puck clearance (m)';

colormap(axHeat, turbo);

% Put ticks at the actual configuration angles.
xticks(axHeat, azimuthValues);
yticks(axHeat, thetaValues);

axHeat.XGrid = 'on';
axHeat.YGrid = 'on';
axHeat.Layer = 'top';

%% 8A. Set color limits

finiteClearances = clearanceGrid( ...
    isfinite(clearanceGrid));

if isempty(finiteClearances)

    warning('No valid clearance measurements are available.');

    text(axHeat, ...
        mean(xlim(axHeat)), ...
        mean(ylim(axHeat)), ...
        'No valid clearance samples', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'Color', 'k');

else

    clearanceMin = min(finiteClearances);
    clearanceMax = max(finiteClearances);

    fprintf('\nMean clearance range: %.4f to %.4f m\n', ...
        clearanceMin, clearanceMax);

    % Include zero in the color scale:
    %   negative = overlap
    %   zero     = contact
    %   positive = miss
    lowerLimit = min(0, clearanceMin);
    upperLimit = max(0, clearanceMax);

    % Avoid identical color limits in the degenerate all-zero case.
    if abs(upperLimit - lowerLimit) < 1e-12

        lowerLimit = -0.05;
        upperLimit = 0.05;

    end

    clim(axHeat, [lowerLimit upperLimit]);

end


%% 8B. Display sample counts in populated cells

% Each cell's number indicates how many valid trajectories contributed
% to its mean clearance.
for i = 1:nTheta

    for j = 1:nAzimuth

        if sampleCountGrid(i,j) > 0

            text(axHeat, ...
                azimuthValues(j), ...
                thetaValues(i), ...
                sprintf('n=%d', sampleCountGrid(i,j)), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', 8, ...
                'FontWeight', 'bold', ...
                'Color', 'k');

        end

    end

end


%% 8C. Mark the configuration with the lowest mean clearance

% This identifies the closest sampled configuration.
% It does NOT necessarily identify a reliably optimal configuration,
% particularly when only one trajectory was collected for a cell.

candidateClearances = clearanceGrid;
candidateClearances(~isfinite(candidateClearances)) = Inf;

[minimumClearance, bestIndex] = min(candidateClearances(:));

if isfinite(minimumClearance)

    [bestThetaIndex, bestAzimuthIndex] = ...
        ind2sub(size(clearanceGrid), bestIndex);

    bestTheta = thetaValues(bestThetaIndex);
    bestAzimuth = azimuthValues(bestAzimuthIndex);

    bestSampleCount = ...
        sampleCountGrid(bestThetaIndex, bestAzimuthIndex);

    plot(axHeat, ...
        bestAzimuth, bestTheta, ...
        'wp', ...
        'MarkerFaceColor', 'k', ...
        'MarkerSize', 14);

    fprintf('\nClosest sampled configuration:\n');

    fprintf('  Elevation: %.2f degrees\n', bestTheta);

    fprintf('  Azimuth:   %.2f degrees\n', bestAzimuth);

    fprintf('  Mean clearance: %.4f m\n', minimumClearance);

    fprintf('  Valid samples: %d\n', bestSampleCount);

end

hold(axHeat, 'off');


%% Local helper function

function [positions, hitFlags] = s5_extractImpactPositions(data)

    if ~istable(data)
        error('results.impact_positions must be a table.');
    end

    requiredColumns = {
        'ImpactX_m'
        'ImpactY_m'
        'ImpactZ_m'
        'Hit'
    };

    if ~all(ismember(requiredColumns, ...
            data.Properties.VariableNames))

        error('Impact-position table is missing required columns.');

    end

    positions = [
        data.ImpactX_m, ...
        data.ImpactY_m, ...
        data.ImpactZ_m
    ];

    hitFlags = logical(data.Hit(:));

    if size(positions,1) ~= numel(hitFlags)
        error('Impact positions and hit flags have inconsistent sizes.');
    end

end