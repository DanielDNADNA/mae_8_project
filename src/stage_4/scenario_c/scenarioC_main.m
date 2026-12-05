%% Stage 4 Scenario C: Multiple Pucks on a Tilted Podium
% Identical frictionless pucks, elastic collisions with the wall and with
% each other. All pucks start at the same speed in random directions.
% The podium is tilted, so pucks drift downhill.
%
% Every number comes from config_project.m: g, A, x, y, z from
% Stages 1-3 and the Scenario C values (all named cfg.C_...). Scenario C
% does not use any Scenario A or B variable. Change a value in
% config_project.m and every function below uses it.
%
% This script only coordinates the work; each step is its own function
% so Stage 5 can call it directly:
%   simulateScenarioC     the simulation
%   steadyTimeC        when the system reaches steady state
%   sigma2C            "temperature" sigma^2 (kinetic and theory)
%   speedDistC         speed distribution vs Maxwell-Boltzmann
%   densityC           density p(x, y) vs Boltzmann (barometric) law
%   hitProbabilityC    hit probability for each aim point
%   puckStateAtTimeC   puck states at any time (Stage 5)
%   podiumToWorld / worldToPodium   podium <-> Stage 3 world frame
%   plotScenarioC, animateScenarioC   figures and video
%
% Outputs:
%   data/stage_4C_results.mat            simulation and analysis (Stage 5)
%   data/stage_4C_summary.csv            key numbers
%   data/stage_4C_size_study.csv         puck-size study
%   data/stage_4C_density_map.csv        p(x, y) grid for aiming
%   figures/stage_4C/                    figures (PNG + combined PDF)
%   animations/stage_4C_*.mp4            animation

clear;
clc;
close all;

%% 1. Project setup

scenarioC_dir = fileparts(mfilename('fullpath'));
stage4_dir = fileparts(scenarioC_dir);
src_dir = fileparts(stage4_dir);
project_root = fileparts(src_dir);

addpath(src_dir);
addpath(scenarioC_dir);

cfg = config_project();

% Check required configuration fields.
required_fields = {'g', 'A', 'x', 'y', 'z', 'figures', 'data', 'animations', ...
    'C_arenaR', 'C_puckR', 'C_numPucks', 'C_v0', 'C_tiltDeg', ...
    'C_startGap', 'C_maxTries', 'C_T', 'C_dt', 'C_recDt', 'C_tEq', ...
    'C_seed', 'C_maxStepFrac', 'C_sizeRatios', 'C_sizeT', 'C_sizeTEq', ...
    'C_sizeSeed', 'C_sizeBinsY', 'C_tShow', 'C_window', 'C_snapTimes', ...
    'C_speedRange', 'C_speedBins', 'C_speedMapBins', 'C_ksNoise', ...
    'C_nBinsY', 'C_nBins2D', 'C_fitRange', 'C_edgeCells', ...
    'C_theoryGrid', 'C_plotGrid', 'C_steadyWindow', 'C_steadySmooth', ...
    'C_steadyKsFactor', 'C_steadyKeTol', 'C_steadyRefFrac', 'C_center', ...
    'C_downhillAzimuthDeg', 'C_projectileR', 'C_aimGrid', 'C_aimSigma', ...
    'C_hitModelGrid', 'C_animT', 'C_animStride', 'C_animView', ...
    'C_animTrack', 'C_frameRate', 'C_puckPolygon', 'C_exportDPI'};

for i = 1:numel(required_fields)
    if ~isfield(cfg, required_fields{i})
        error('Missing configuration field: cfg.%s', required_fields{i});
    end
end

fprintf('Stage 4C: %d pucks, puckR/arenaR = %.3f, tilt = %g deg, ', ...
    cfg.C_numPucks, cfg.C_puckR / cfg.C_arenaR, cfg.C_tiltDeg);
fprintf('along-slope g = %.3f m/s^2\n', cfg.g * sind(cfg.C_tiltDeg));

%% 2. Main simulation

fprintf('Running main simulation (%g s)...\n', cfg.C_T);
tic;
S = simulateScenarioC(cfg);
fprintf('Done in %.1f s (%d wall, %d puck-puck collisions).\n', ...
    toc, S.nWall, S.nPair);

energyDrift = max(abs(S.E - S.E(1))) / abs(S.E(1));
fprintf('Max relative energy drift: %.2e\n', energyDrift);

%% 3. Steady state

steady = steadyTimeC(S);
tEq = cfg.C_tEq;

fprintf('\nEstimated steady-state time: %.0f s (statistics use t >= %g s)\n', ...
    steady.tSteady, tEq);

if isnan(steady.tSteady) || steady.tSteady > tEq
    warning(['Steady state not clearly reached before C_tEq = %g s. ', ...
        'Consider increasing cfg.C_tEq or cfg.C_T.'], tEq);
end

%% 4. Temperature, speed and density

sig = sigma2C(S, tEq);
speed = speedDistC(S, sig.kin, tEq);
dens = densityC(S, tEq, sig.th);

fprintf('\n--- Equilibrium results (t >= %g s) ---\n', tEq);
fprintf('sigma^2 from kinetic energy  <v^2>/2   : %.4f m^2/s^2\n', sig.kin);
fprintf('sigma^2 from density slope             : %.4f m^2/s^2\n', ...
    dens.sig2slope);
fprintf('sigma^2 point-puck theory (energy)     : %.4f m^2/s^2\n', sig.th);
fprintf('  measured/theory = %.3f (point-puck theory ignores puck size)\n', ...
    sig.ratio);
fprintf('Speed shape vs Maxwell-Boltzmann: KS = %.4f\n', speed.ksLate);
fprintf('Mean height <y>: sim %.4f m, theory %.4f m\n', ...
    dens.meanY, dens.meanYth);
fprintf('Downhill/uphill ratio: sim %.2f, theory %.2f\n', ...
    dens.ratioBT, dens.ratioBTth);

%% 5. Puck-size study (C_puckR/C_arenaR from cfg.C_sizeRatios)

nS = numel(cfg.C_sizeRatios);
studyCells = cell(nS, 1);

for k = 1:nS

    rR = cfg.C_sizeRatios(k);
    fprintf('Size study %d/%d: puckR/arenaR = %.3f ...\n', k, nS, rR);

    cfgk = cfg;
    cfgk.C_puckR = rR * cfg.C_arenaR;
    cfgk.C_T = cfg.C_sizeT;
    cfgk.C_seed = cfg.C_sizeSeed + k;
    cfgk.C_nBinsY = cfg.C_sizeBinsY;

    Sk = simulateScenarioC(cfgk);
    sk = sigma2C(Sk, cfg.C_sizeTEq);
    Dk = densityC(Sk, cfg.C_sizeTEq, sk.th);

    s.rR = rR;
    s.phi = cfgk.C_numPucks * cfgk.C_puckR^2 / cfgk.C_arenaR^2;
    s.Re = cfgk.C_arenaR - cfgk.C_puckR;
    s.sigKin = sk.kin;
    s.sigTh = sk.th;
    s.sigSlope = Dk.sig2slope;
    s.ks = ksMaxwellC(sk.vLate, sk.kin);
    s.ksNoise = cfg.C_ksNoise / sqrt(numel(sk.vLate));
    s.meanY = Dk.meanY;
    s.meanYth = Dk.meanYth;
    s.ratioBT = Dk.ratioBT;
    s.ratioBTth = Dk.ratioBTth;
    s.rmsErr = sqrt(mean((Dk.pY - Dk.pYth).^2)) / max(Dk.pYth);
    s.energyDrift = max(abs(Sk.E - Sk.E(1))) / abs(Sk.E(1));
    s.y = Dk.y;
    s.yFine = Dk.yFine;
    s.pYthFine = Dk.pYthFine;
    s.vScaled = sk.vLate / sqrt(sk.kin);

    studyCells{k} = s;

end

study = [studyCells{:}];
studyTable = struct2table(rmfield(study, {'y', 'yFine', 'pYthFine', 'vScaled'}));
disp(studyTable);

%% 6. Hit probability map (preview for Stage 5)

Re = cfg.C_arenaR - cfg.C_puckR;
xg = linspace(-Re, Re, cfg.C_aimGrid);
[AX, AY] = meshgrid(xg, xg);
insideAim = hypot(AX, AY) <= Re;
aims = [AX(insideAim), AY(insideAim)];

HPall = hitProbabilityC(S, aims, tEq, sig.th);

hitMap = nan(size(AX));
hitMap(insideAim) = HPall.p;

[pBest, iBest] = max(HPall.p);
best = aims(iBest, :);
HPbest = hitProbabilityC(S, best, tEq);

hit.xg = xg;
hit.map = hitMap;
hit.best = best;
hit.pBest = pBest;
hit.pBestModel = HPall.pModel(iBest);
hit.conv = HPbest.conv;

bestWorld = podiumToWorld(cfg, best(1), best(2));

fprintf('\nBest aim point: podium (%.2f, %.2f) m = world (%.2f, %.2f, %.2f) m\n', ...
    best(1), best(2), bestWorld(1), bestWorld(2), bestWorld(3));
fprintf('Hit probability there: %.3f (Boltzmann model %.3f, %d shots)\n', ...
    pBest, hit.pBestModel, HPbest.nShots);

%% 7. Figures

res.cfg = cfg;
res.S = S;
res.tEq = tEq;
res.sig = sig;
res.speed = speed;
res.steady = steady;
res.dens = dens;
res.study = study;
res.hit = hit;

figure_dir = fullfile(cfg.figures, 'stage_4C');
plotScenarioC(res, figure_dir);

%% 8. Export data (for Stage 5)

data_dir = cfg.data;

if ~isfolder(data_dir)
    mkdir(data_dir);
end

save(fullfile(data_dir, 'stage_4C_results.mat'), ...
    'cfg', 'S', 'tEq', 'sig', 'steady', 'dens', 'hit', '-v7.3');

summary = table(cfg.C_numPucks, cfg.C_puckR / cfg.C_arenaR, cfg.C_tiltDeg, ...
    tEq, steady.tSteady, energyDrift, sig.kin, dens.sig2slope, sig.th, ...
    speed.ksLate, dens.meanY, dens.meanYth, dens.ratioBT, dens.ratioBTth, ...
    best(1), best(2), pBest, hit.pBestModel, ...
    'VariableNames', {'numPucks', 'puckR_over_arenaR', 'tilt_deg', 'tEq', ...
    't_steady', 'energy_drift', 'sig2_kinetic', 'sig2_density_slope', ...
    'sig2_theory', 'KS_speed', 'meanY_sim', 'meanY_theory', ...
    'downhill_uphill_sim', 'downhill_uphill_theory', ...
    'best_aim_x', 'best_aim_y', 'p_hit_best', 'p_hit_model'});
writetable(summary, fullfile(data_dir, 'stage_4C_summary.csv'));

writetable(studyTable, fullfile(data_dir, 'stage_4C_size_study.csv'));

[MX, MY] = meshgrid(dens.xc, dens.xc);
densityTable = table(MX(:), MY(:), dens.map(:), dens.mapTh(:), ...
    'VariableNames', {'x_m', 'y_m', 'p_sim_per_m2', 'p_theory_per_m2'});
writetable(densityTable, fullfile(data_dir, 'stage_4C_density_map.csv'));

fprintf('Scenario C data saved in: %s\n', data_dir);

%% 9. Animation

video_filename = sprintf('stage_4C_pucks, %d, %.3f, %g.mp4', ...
    cfg.C_numPucks, cfg.C_puckR / cfg.C_arenaR, cfg.C_tiltDeg);

animateScenarioC(S, cfg.animations, video_filename);

%% 10. Completion

fprintf('\nStage 4C execution completed.\n');
