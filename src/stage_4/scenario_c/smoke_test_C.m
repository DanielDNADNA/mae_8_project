%% Stage 4 Scenario C: smoke test
% Runs every Scenario C function on a short simulation and checks basic
% properties. Run this first after any change; it should finish quickly
% and print all PASS.
%
% It uses config_project.m and only shortens the run: C_T, C_numPucks
% and C_tEq are replaced by C_smokeT, C_smokeN and C_smokeTEq. All test
% limits are cfg.C_smokeTol.

clear;
clc;
close all;

%% Setup

scenarioC_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(fileparts(scenarioC_dir));

addpath(src_dir);
addpath(scenarioC_dir);

cfg = config_project();
cfg.C_T = cfg.C_smokeT;             % short run for the test
cfg.C_numPucks = cfg.C_smokeN;
tEq = cfg.C_smokeTEq;
tol = cfg.C_smokeTol;

Re = cfg.C_arenaR - cfg.C_puckR;
checks = {};

%% Simulation

S = simulateScenarioC(cfg);

nRecExpected = floor(round(cfg.C_T / cfg.C_dt) / round(cfg.C_recDt / cfg.C_dt)) + 1;
checks = add_check(checks, 'record count', numel(S.t) == nRecExpected, ...
    numel(S.t));

drift = max(abs(S.E - S.E(1))) / abs(S.E(1));
checks = add_check(checks, 'energy conserved', drift < tol.energy, drift);

rMax = max(hypot(S.X(:), S.Y(:)));
checks = add_check(checks, 'pucks stay on podium (r <= C_arenaR - C_puckR)', ...
    rMax <= Re + tol.roundoff, rMax);

minGap = inf;
for k = 1:numel(S.t)
    d = hypot(S.X(k, :) - S.X(k, :).', S.Y(k, :) - S.Y(k, :).');
    d(logical(eye(cfg.C_numPucks))) = inf;
    minGap = min(minGap, min(d(:)) / (2 * cfg.C_puckR));
end
checks = add_check(checks, 'no deep overlaps (min distance / 2r)', ...
    minGap > tol.minGap, minGap);

checks = add_check(checks, 'initial speeds all equal C_v0', ...
    max(abs(S.Sp(1, :) - cfg.C_v0)) < tol.roundoff, ...
    max(abs(S.Sp(1, :) - cfg.C_v0)));

%% Same start from a given state reproduces the run

state0.x = S.X(1, :)';
state0.y = S.Y(1, :)';
state0.vx = S.VX(1, :)';
state0.vy = S.VY(1, :)';
S2 = simulateScenarioC(cfg, state0);
checks = add_check(checks, 'state0 input reproduces the run', ...
    isequal(S2.X, S.X) && isequal(S2.VY, S.VY), max(abs(S2.X(:) - S.X(:))));

%% Changing config changes the run

cfgSeed = cfg;
cfgSeed.C_seed = cfg.C_seed + 1;
S3 = simulateScenarioC(cfgSeed);
checks = add_check(checks, 'different cfg.C_seed gives a different start', ...
    ~isequal(S3.X(1, :), S.X(1, :)), max(abs(S3.X(1, :) - S.X(1, :))));

%% Analysis functions

sig = sigma2C(S, tEq);
checks = add_check(checks, 'sigma2C returns positive values', ...
    sig.kin > 0 && sig.th > 0, sig.kin);

SD = speedDistC(S, sig.kin, tEq);
checks = add_check(checks, 'speedDistC KS in [0, 1]', ...
    SD.ksLate >= 0 && SD.ksLate <= 1, SD.ksLate);

ST = steadyTimeC(S);
checks = add_check(checks, 'steadyTimeC runs', isfield(ST, 'tSteady'), ST.tSteady);

D = densityC(S, tEq, sig.th);
mapSum = sum(D.map(:), 'omitnan') * D.dA;
checks = add_check(checks, 'density map integrates to <= 1', ...
    mapSum > tol.mapSum && mapSum <= 1 + tol.roundoff, mapSum);
thSum = sum(D.mapTh(:), 'omitnan') * D.dA;
checks = add_check(checks, 'theory map integrates to <= 1', ...
    thSum > tol.mapSum && thSum <= 1 + tol.roundoff, thSum);

aims = [0, -cfg.C_smokeAimY * Re; 0, cfg.C_smokeAimY * Re];
HP = hitProbabilityC(S, aims, tEq, sig.th);
checks = add_check(checks, 'hit probabilities in [0, 1]', ...
    all(HP.p >= 0 & HP.p <= 1), max(HP.p));

%% Flat podium: theory sigma^2 equals the energy per puck

cfgFlat = cfg;
cfgFlat.C_tiltDeg = 0;
Sflat = simulateScenarioC(cfgFlat);
sflat = sigma2C(Sflat, tEq);
checks = add_check(checks, 'flat podium: sigma^2 = C_v0^2/2', ...
    abs(sflat.th - cfg.C_v0^2 / 2) < tol.roundoff, sflat.th);

%% Puck state at a given time

kMid = ceil(numel(S.t) / 2);
st = puckStateAtTimeC(S, S.t(kMid));
checks = add_check(checks, 'state at a record time equals the record', ...
    max(abs(st.x - S.X(kMid, :))) < tol.roundoff, max(abs(st.x - S.X(kMid, :))));

tq = [mean(S.t(1:2)); mean(S.t(end - 1:end))];
st = puckStateAtTimeC(S, tq);
checks = add_check(checks, 'state query size (times x pucks)', ...
    isequal(size(st.x), [numel(tq), cfg.C_numPucks]) && ...
    isequal(size(st.world), [3, cfg.C_numPucks, numel(tq)]), numel(st.x));

%% Podium <-> world frame

xT = cfg.C_smokeXY(1, :) * Re;
yT = cfg.C_smokeXY(2, :) * Re;
[W, B] = podiumToWorld(cfg, xT, yT);

W0 = podiumToWorld(cfg, 0, 0);
checks = add_check(checks, 'podium centre maps to cfg.C_center', ...
    norm(W0 - cfg.C_center(:)) < tol.roundoff, norm(W0 - cfg.C_center(:)));

checks = add_check(checks, 'frame vectors orthonormal, ex x ey = n', ...
    norm(cross(B.ex, B.ey) - B.n) < tol.roundoff && ...
    abs(norm(B.ex) - 1) < tol.roundoff && abs(norm(B.ey) - 1) < tol.roundoff, ...
    norm(cross(B.ex, B.ey) - B.n));

checks = add_check(checks, 'uphill rises by sin(tilt) per metre', ...
    abs(B.ey(2) - sind(cfg.C_tiltDeg)) < tol.roundoff, B.ey(2));

downhillXZ = -B.ey([1 3]) / norm(B.ey([1 3]));
azErr = norm(downhillXZ - [cosd(cfg.C_downhillAzimuthDeg); ...
    sind(cfg.C_downhillAzimuthDeg)]);
checks = add_check(checks, 'downhill points along C_downhillAzimuthDeg', ...
    azErr < tol.roundoff, azErr);

[xb, yb, hb] = worldToPodium(cfg, W);
roundTrip = max(abs([xb - xT, yb - yT, hb]));
checks = add_check(checks, 'world -> podium round trip', ...
    roundTrip < tol.roundoff, roundTrip);

%% Report

results = cell2table(checks, 'VariableNames', {'check', 'pass', 'value'});
disp(results);

if all(results.pass)
    fprintf('Smoke test: all %d checks PASSED.\n', height(results));
else
    error('Smoke test: %d of %d checks FAILED.', ...
        sum(~results.pass), height(results));
end


function checks = add_check(checks, name, ok, value)
    % Appends one row {name, pass, value} to the list of checks.

    checks = [checks; {name, logical(ok), double(value)}];

end
