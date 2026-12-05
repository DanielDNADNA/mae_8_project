%% Stage 4 Scenario C: verification
% Checks that build confidence in the Scenario C results, as asked in
% the project description (limiting cases, conservation laws,
% comparison with theory, convergence). All runs start from
% config_project.m and change only the quantity being tested; every
% run length, test setting and tolerance is a cfg.C_veri... value there.
%
%   V1  Energy conservation (KE + PE) with the config_project settings
%   V2  Limiting case: flat podium (tilt = 0). Kinetic energy is then
%       conserved, so sigma^2 = C_v0^2/2 exactly, and the density
%       must be uniform (no downhill side).
%   V3  Limiting case: one puck on a flat podium = Scenario A. Speed and
%       angular momentum are conserved and the puck never enters the
%       central disk of radius d = |x0 x v0| / v0.
%   V4  Theory: small pucks (C_puckR/C_arenaR = C_veriSmallRatio) behave
%       like an ideal gas, so sigma^2, <y> and the downhill/uphill ratio
%       match the point-puck Boltzmann theory.
%   V5  Time-step convergence: halving C_dt does not change the results.
%   V6  Monte Carlo convergence of the hit-probability estimate.
%
% Results: data/validation_stage_4/scenario_c/stage_4C_verification.csv
%          and stage_4C_verification.png in the same folder.

clear;
clc;
close all;

%% Setup

veri_dir = fileparts(mfilename('fullpath'));
scenarioC_dir = fileparts(veri_dir);
src_dir = fileparts(fileparts(scenarioC_dir));

addpath(src_dir);
addpath(scenarioC_dir);

cfg = config_project();
cfg.C_T = cfg.C_veriT;
Re = cfg.C_arenaR - cfg.C_puckR;
tEq = cfg.C_veriTEq;
tol = cfg.C_veriTol;

out_dir = fullfile(cfg.data, 'validation_stage_4', 'scenario_c');
if ~isfolder(out_dir)
    mkdir(out_dir);
end

rows = {};

%% V1: energy conservation

fprintf('V1: energy conservation...\n');
S1 = simulateScenarioC(cfg);
drift = max(abs(S1.E - S1.E(1))) / abs(S1.E(1));
rows = add_row(rows, 'V1 energy drift (max |dE|/|E0|)', drift, 0, tol.energy);

%% V2: flat podium

fprintf('V2: flat podium...\n');
cfg2 = cfg;
cfg2.C_tiltDeg = 0;
S2 = simulateScenarioC(cfg2);
s2 = sigma2C(S2, tEq);
D2 = densityC(S2, tEq, s2.th);
SD2 = speedDistC(S2, s2.kin, tEq);

rows = add_row(rows, 'V2 flat: sigma^2_kin / (C_v0^2/2)', ...
    s2.kin / (cfg.C_v0^2 / 2), 1, tol.flatSigma);
rows = add_row(rows, 'V2 flat: mean height <y>/Re', D2.meanY / Re, 0, ...
    tol.flatMeanY);
rows = add_row(rows, 'V2 flat: downhill/uphill ratio', D2.ratioBT, 1, ...
    tol.flatRatio);
rows = add_row(rows, 'V2 flat: KS speed vs Maxwell-Boltzmann', ...
    SD2.ksLate, 0, tol.flatKS);

%% V3: one puck on a flat podium = Scenario A

fprintf('V3: single puck (Scenario A limit)...\n');
cfg3 = cfg;
cfg3.C_tiltDeg = 0;
cfg3.C_numPucks = 1;
cfg3.C_T = cfg.C_veriOneT;
% Small dt: putting the puck back on the wall shrinks its angular
% momentum by Re/(Re + overshoot) per bounce (overshoot ~ v*dt/2).
cfg3.C_dt = cfg.C_dt / cfg.C_veriOneDtFactor;

x0 = cfg.C_veriOneX0 * Re;
a0 = cfg.C_veriOneAngleDeg;
state0 = struct('x', x0, 'y', 0, ...
    'vx', cfg.C_v0 * cosd(a0), 'vy', cfg.C_v0 * sind(a0));
S3 = simulateScenarioC(cfg3, state0);

dTheory = abs(x0 * sind(a0));           % closest approach to the centre
L = S3.X .* S3.VY - S3.Y .* S3.VX;      % angular momentum per unit mass

rows = add_row(rows, 'V3 one puck: speed change (m/s)', ...
    max(abs(S3.Sp - cfg.C_v0)), 0, tol.oneSpeed);
rows = add_row(rows, 'V3 one puck: angular momentum change / L0', ...
    max(abs(L - L(1))) / abs(L(1)), 0, tol.oneL);
rows = add_row(rows, 'V3 one puck: min radius / d_theory', ...
    min(hypot(S3.X, S3.Y)) / dTheory, 1, tol.oneRadius);

%% V4: small pucks vs point-puck theory

fprintf('V4: small pucks vs theory...\n');
cfg4 = cfg;
cfg4.C_puckR = cfg.C_veriSmallRatio * cfg.C_arenaR;
cfg4.C_seed = cfg.C_veriSmallSeed;
S4 = simulateScenarioC(cfg4);
s4 = sigma2C(S4, tEq);
D4 = densityC(S4, tEq, s4.th);
Re4 = cfg4.C_arenaR - cfg4.C_puckR;

rows = add_row(rows, 'V4 small pucks: sigma^2_kin / sigma^2_theory', ...
    s4.ratio, 1, tol.smallSigma);
rows = add_row(rows, 'V4 small pucks: sigma^2_slope / sigma^2_theory', ...
    D4.sig2slope / s4.th, 1, tol.smallSlope);
rows = add_row(rows, 'V4 small pucks: (<y>_sim - <y>_theory) / Re', ...
    (D4.meanY - D4.meanYth) / Re4, 0, tol.smallMeanY);
rows = add_row(rows, 'V4 small pucks: downhill/uphill sim / theory', ...
    D4.ratioBT / D4.ratioBTth, 1, tol.smallRatio);

%% V5: time-step convergence

fprintf('V5: time-step convergence...\n');
cfg5 = cfg;
cfg5.C_dt = cfg.C_dt / 2;
S5 = simulateScenarioC(cfg5);
s1 = sigma2C(S1, tEq);
s5 = sigma2C(S5, tEq);
D1 = densityC(S1, tEq, s1.th);
D5 = densityC(S5, tEq, s5.th);

% Same start, but the motion is chaotic: compare statistics, not paths.
rows = add_row(rows, 'V5 dt vs dt/2: sigma^2_kin ratio', ...
    s5.kin / s1.kin, 1, tol.dtSigma);
rows = add_row(rows, 'V5 dt vs dt/2: mean height difference / Re', ...
    (D5.meanY - D1.meanY) / Re, 0, tol.dtMeanY);

%% V6: Monte Carlo convergence of the hit probability

fprintf('V6: hit-probability convergence...\n');
HP = hitProbabilityC(S1, [0, cfg.C_veriAimY * Re], tEq);
half = round(numel(HP.conv.p) / 2);
rows = add_row(rows, 'V6 hit prob: |p(half the shots) - p(all)|', ...
    abs(HP.conv.p(half) - HP.conv.p(end)), 0, ...
    max(tol.hitConv, tol.hitConvSE * HP.conv.se(end)));

%% Report

results = cell2table(rows, 'VariableNames', ...
    {'check', 'value', 'expected', 'tolerance', 'pass'});
disp(results);
writetable(results, fullfile(out_dir, 'stage_4C_verification.csv'));

fprintf('%d of %d verification checks passed.\n', ...
    sum(results.pass), height(results));

%% Figures

fig = figure('Name', 'Stage 4C Verification', 'Color', 'w', ...
    'Position', [50 50 1300 800]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact');
title(tl, 'Stage 4C verification');

ax = nexttile(tl);
plot(ax, S1.t, (S1.E - S1.E(1)) / abs(S1.E(1)), 'k');
grid(ax, 'on');
xlabel(ax, 'Time (s)');
ylabel(ax, '(E - E_0) / |E_0|');
title(ax, 'V1  Total energy drift');

ax = nexttile(tl);
plot(ax, D2.yc, D2.rho, 'bo-');
hold(ax, 'on');
grid(ax, 'on');
yline(ax, 1 / (pi * Re^2), 'r--', 'uniform');
xlabel(ax, 'Up-slope Position y (m)');
ylabel(ax, 'Areal density (1/m^2)');
title(ax, 'V2  Flat podium: density is uniform');

ax = nexttile(tl);
theta = linspace(0, 2 * pi, cfg.C_plotGrid);
plot(ax, S3.X, S3.Y, 'b');
hold(ax, 'on');
axis(ax, 'equal');
grid(ax, 'on');
plot(ax, Re * cos(theta), Re * sin(theta), 'k', 'LineWidth', 1.5);
fill(ax, dTheory * cos(theta), dTheory * sin(theta), 'r', ...
    'FaceAlpha', 0.25, 'EdgeColor', 'r');
xlabel(ax, 'x (m)');
ylabel(ax, 'y (m)');
title(ax, 'V3  One puck never enters the red disk (Scenario A)');

ax = nexttile(tl);
semilogy(ax, D4.yc(D4.valid), D4.rho(D4.valid), 'bo');
hold(ax, 'on');
grid(ax, 'on');
semilogy(ax, D4.yc, D4.rhoTh, 'r', 'LineWidth', 1.5);
xlabel(ax, 'Up-slope Position y (m)');
ylabel(ax, 'Areal density (1/m^2)');
legend(ax, 'simulation', 'Boltzmann theory');
title(ax, 'V4  Small pucks follow the point-puck theory');

ax = nexttile(tl);
plot(ax, D1.yc, D1.pY, 'o-', 'LineWidth', 1.5);
hold(ax, 'on');
plot(ax, D5.yc, D5.pY, 's--', 'LineWidth', 1.5);
grid(ax, 'on');
xlabel(ax, 'Up-slope Position y (m)');
ylabel(ax, 'pdf (1/m)');
legend(ax, sprintf('dt = %g s', cfg.C_dt), sprintf('dt = %g s', cfg5.C_dt));
title(ax, 'V5  Height pdf does not change with dt');

ax = nexttile(tl);
semilogx(ax, HP.conv.n, HP.conv.p, 'b', 'LineWidth', 1.2);
hold(ax, 'on');
grid(ax, 'on');
semilogx(ax, HP.conv.n, HP.conv.p + cfg.C_errBand * HP.conv.se, 'b:');
semilogx(ax, HP.conv.n, HP.conv.p - cfg.C_errBand * HP.conv.se, 'b:');
xlabel(ax, 'Number of simulated shots');
ylabel(ax, 'Hit probability');
title(ax, 'V6  Hit-probability estimate settles');

exportgraphics(fig, fullfile(out_dir, 'stage_4C_verification.png'), ...
    'Resolution', cfg.C_exportDPI);

fprintf('Verification results saved in: %s\n', out_dir);


function rows = add_row(rows, name, value, expected, tolerance)
    % Appends one verification result; pass if |value - expected| <= tolerance.

    pass = abs(value - expected) <= tolerance;
    rows = [rows; {name, value, expected, tolerance, pass}];

end
