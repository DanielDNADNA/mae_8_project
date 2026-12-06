%[text] # MAE 8 Project Report: Projectile Motion and Targeting
%[text] **Group 25**
%[text] *How to edit (delete this note before submitting):* this is a Live Script saved as plain text, so Git can merge edits. Write only in your own section. Pull before you start, then commit and push when you finish. Before submitting, open it in MATLAB, choose Save As \> Live Script (.mlx), run it, and export to PDF.
%%
%[text] ## Setup
%[text] Adds the project folders to the path and loads all parameters from `config_project.m`.
report_dir = fileparts(mfilename('fullpath'));
if isempty(report_dir) || ~isfile(fullfile(fileparts(report_dir), 'src', 'config_project.m'))
    report_dir = pwd;                       % run from the report folder
end
project_root = fileparts(report_dir);
addpath(genpath(fullfile(project_root, 'src')));
cfg = config_project();
%%
%[text] ## 1. Introduction
%[text] *(To be written.)*
%%
%[text] ## 2. Stage 1: Projectile Without Drag
%[text] *Author: Daniel*
%[text] **Model.** A point projectile is launched from the origin with speed $v\_0 = 20$ m/s at angle $\\theta$ above the horizontal. The only force is gravity ($g = 9.8$ m/s$^2$), so $x(t) = v\_0\\cos\\theta\\, t$ and $y(t) = v\_0\\sin\\theta\\, t - \\frac{1}{2} g t^2$. The target is at $(x\_T, y\_T) = (5, 5)$ m. Code: `src/stage_1/`; the target and launch speed are `cfg.x`, `cfg.y` and `cfg.v0` in `config_project.m`.
%[text] **Method.** Eliminating $t$ gives the trajectory $y = x\\tan\\theta - \\frac{g x^2}{2 v\_0^2\\cos^2\\theta}$. Using $1/\\cos^2\\theta = 1 + \\tan^2\\theta$ turns this into a quadratic in $\\tan\\theta$, so the launch angles are found exactly (`launch_angle.m`):
%[text] $\\tan\\theta = \\frac{v\_0^2}{g x\_T}\\left(1 \\pm \\sqrt{1 - \\frac{2 g y\_T}{v\_0^2} - \\frac{g^2 x\_T^2}{v\_0^4}}\\right)$
%[text] If the number under the square root is negative the target is out of reach; if it is zero there is one angle; otherwise there are two (a low and a high shot). The time to reach the target is $t\_T = x\_T/(v\_0\\cos\\theta)$. `trajectory_data.m` samples the path at 200 points up to $t\_T$, and `animate_trajectory.m` saves it as an MP4 video in `animations/`.
theta1 = sort(launch_angle(cfg.v0, cfg.x, cfg.y));
tTarget1 = cfg.x ./ (cfg.v0 * cos(theta1));
for i = 1:numel(theta1)
    yAtTarget1 = cfg.v0 * sin(theta1(i)) * tTarget1(i) - 0.5 * cfg.g * tTarget1(i)^2;
    fprintf('Stage 1 angle %d: %.4f deg, reaches the target after %.4f s, miss %.1e m\n', ...
        i, rad2deg(theta1(i)), tTarget1(i), abs(yAtTarget1 - cfg.y));
end
%%
figure('Color', 'w');
hold on;
grid on;
axis equal;
for i = 1:numel(theta1)
    [~, xs, ys] = trajectory_data(theta1(i), cfg.v0, cfg.x);
    plot(xs, ys, 'LineWidth', 1.5);
end
plot(cfg.x, cfg.y, 'kx', 'MarkerSize', 12, 'LineWidth', 2);
xlabel('Horizontal position x (m)');
ylabel('Height y (m)');
legend([arrayfun(@(a) sprintf('theta = %.2f deg', a), rad2deg(theta1), ...
    'UniformOutput', false), {'target'}], 'Location', 'northwest');
title('Stage 1: trajectories without drag');
%[text] **Results.** Two angles reach the target: a low shot at $\\theta = 48.77^\\circ$ (0.38 s to the target) and a high shot at $\\theta = 86.23^\\circ$ (3.80 s). The high shot climbs to about 20 m and reaches the target on the way down, so it spends ten times longer in the air. The two angles are not symmetric about $45^\\circ$ because the target is above the launch point. Videos: `animations/stage_1_trajectory_*.mp4`.
%[text] **Verification.** Substituting each angle back into $y(t\_T)$ gives the miss printed above, which is zero to round-off. These exact angles are also the reference for Stage 2 with drag turned off and for Stage 3.
%%
%[text] ## 3. Stage 2: Projectile With Drag
%[text] *Author: Daniel*
%[text] **Model.** The projectile is now a baseball ($m = 0.145$ kg, cross-section $A = 0.00419$ m$^2$, drag coefficient $C\_d = 0.47$, air density $\\rho = 1.225$ kg/m$^3$) with quadratic air drag. The equations of motion (`projectile_ode.m`) are
%[text] $\\ddot{x} = -k\\,\\lvert\\mathbf{v}\\rvert\\,v\_x, \\qquad \\ddot{y} = -g - k\\,\\lvert\\mathbf{v}\\rvert\\,v\_y, \\qquad k = \\frac{\\rho C\_d A}{2m} = 0.0083\\ \\mathrm{m^{-1}}$
%[text] There is no closed-form solution, so the state $[x, y, v\_x, v\_y]$ is integrated with `ode45` (relative tolerance $10^{-8}$, absolute tolerance $10^{-10}$). Code: `src/stage_2/`.
%[text] **Method.** `target_error.m` defines the miss distance $e(\\theta) = y(x\_T;\\theta) - y\_T$: it integrates until an event detects $x = x\_T$ and returns the height there (or NaN if the ball hits the ground first). The launch angles are the roots of $e(\\theta) = 0$. `launch_angle_drag.m` first sweeps $\\theta$ from $0.5^\\circ$ to $89.5^\\circ$ in $0.5^\\circ$ steps (`cfg.angleSweep`) to find intervals where $e$ changes sign, then refines each root with `fzero`. Near $90^\\circ$ the ball can no longer reach $x\_T$; there, bisection first finds the reachability boundary so that a valid bracket for `fzero` still exists.
theta2 = launch_angle_drag(cfg);        % also plots e(theta) from the sweep
tTarget2 = zeros(size(theta2));
for i = 1:numel(theta2)
    [err2, ~, tTarget2(i)] = target_error(theta2(i), cfg);
    fprintf('Stage 2 angle %d: %.4f deg (Stage 1: %.4f deg), time %.4f s, miss %.1e m\n', ...
        i, rad2deg(theta2(i)), rad2deg(theta1(i)), tTarget2(i), err2);
end
%%
cfg0 = cfg;
cfg0.k = 0;                             % same model with drag switched off

figure('Color', 'w');
hold on;
grid on;
for i = 1:numel(theta2)
    [~, xd, yd] = trajectory_data_drag(theta2(i), cfg);
    [~, xv, yv] = trajectory_data_drag(theta1(i), cfg0);
    plot(xd, yd, '-', 'LineWidth', 1.5);
    plot(xv, yv, '--', 'LineWidth', 1);
end
plot(cfg.x, cfg.y, 'kx', 'MarkerSize', 12, 'LineWidth', 2);
xlim([0, 3 * cfg.x]);
ylim([0, inf]);
xlabel('Horizontal position x (m)');
ylabel('Height y (m)');
legend('low, with drag', 'low, no drag', 'high, with drag', 'high, no drag', ...
    'target', 'Location', 'northeast');
title('Stage 2: trajectories with and without drag');
%[text] **Results.** Two angles still reach the target: $\\theta = 48.94^\\circ$ (0.39 s) and $\\theta = 85.25^\\circ$ (3.46 s). Drag changes the low shot by only $0.17^\\circ$ because it is short and fast. The high shot changes by about $1^\\circ$: drag removes horizontal speed during its long flight, so it must lean further toward the target to still cover 5 m. With drag the paths are no longer parabolas; the descending part is steeper than the rising part. Videos: `animations/stage_2_trajectory_*.mp4`.
%[text] **Higher-drag test.** To see how sensitive the aim is to drag, we repeat the search with $k$ multiplied by 2, 5 and 10 (for example a lighter or rougher ball) and plot the new trajectories.
dragMult2 = [1 2 5 10];
theta2Drag = cell(size(dragMult2));
for j = 1:numel(dragMult2)
    cfgD = cfg;
    cfgD.k = dragMult2(j) * cfg.k;
    evalc('theta2Drag{j} = launch_angle_drag(cfgD);');   % hide the sweep printout
    close(gcf);                                           % and its sweep figure
    fprintf('k x %2d (k = %.4f 1/m): angles %s deg\n', dragMult2(j), cfgD.k, ...
        mat2str(round(rad2deg(theta2Drag{j}), 2)));
end

figure('Color', 'w');
hold on;
grid on;
colors = lines(numel(dragMult2));
hLow = gobjects(size(dragMult2));
for j = 1:numel(dragMult2)
    cfgD = cfg;
    cfgD.k = dragMult2(j) * cfg.k;
    for i = 1:numel(theta2Drag{j})
        [~, xd, yd] = trajectory_data_drag(theta2Drag{j}(i), cfgD);
        h = plot(xd, yd, 'Color', colors(j, :), 'LineWidth', 1.5);
        if i == 1
            hLow(j) = h;
        else
            h.LineStyle = '--';
        end
    end
end
plot(cfg.x, cfg.y, 'kx', 'MarkerSize', 12, 'LineWidth', 2);
xlim([0, 3 * cfg.x]);
ylim([0, inf]);
xlabel('Horizontal position x (m)');
ylabel('Height y (m)');
legend(hLow, compose('k x %d', dragMult2), 'Location', 'northeast');
title('Stage 2: effect of more drag (solid = low shot, dashed = high shot)');
%[text] As drag grows, the low angle rises ($48.94^\\circ \\to 49.12^\\circ \\to 49.78^\\circ \\to 51.34^\\circ$) and the high angle falls ($85.25^\\circ \\to 84.29^\\circ \\to 81.43^\\circ \\to 76.40^\\circ$). The ball slows down sooner, so the low shot must be lobbed higher to avoid dropping below the target, and the high shot must be flatter to still travel 5 m. The two solutions move toward each other; with $k$ multiplied by 20 the sweep finds no angle at all, so the target is out of reach. Drag therefore matters much more for the high shot, which spends longer in the air.
%[text] **Verification.** With $k = 0$ the numerical model must reproduce the exact Stage 1 solution (`validation_main.m`). Below, the Stage 1 angles are integrated numerically with drag off and compared with the closed-form path at the same times; the tolerance is 1 mm.
maxErr12 = zeros(size(theta1));
for i = 1:numel(theta1)
    [t1, xa, ya] = trajectory_data(theta1(i), cfg.v0, cfg.x);
    [~, xn, yn] = trajectory_data_drag(theta1(i), cfg0, t1);
    maxErr12(i) = max(hypot(xa(:) - xn, ya(:) - yn));
    fprintf('k = 0, theta = %.4f deg: max difference from Stage 1 = %.2e m\n', ...
        rad2deg(theta1(i)), maxErr12(i));
end
fprintf('Drag-free check passed: %d\n', all(maxErr12 <= 1e-3));
%%
%[text] ## 4. Stage 3: Wind and 3D Targeting
%[text] *Author: Daniel*
%[text] **Model.** The motion is now 3D with coordinates $x$ = East, $y$ = Up, $z$ = North, and the target is at $(5, 5, 5)$ m. Drag acts on the velocity *relative to the air*, so wind $\\mathbf{w}$ enters the equation of motion (`projectile_ode_3d.m`):
%[text] $\\dot{\\mathbf{v}} = -k\\,\\lvert\\mathbf{v} - \\mathbf{w}\\rvert\\,(\\mathbf{v} - \\mathbf{w}) - g\\,\\hat{\\mathbf{y}}$
%[text] The launch direction has two angles: elevation $\\theta$ above the horizontal and azimuth $\\psi$, measured from East toward North. Integration stops if the ball hits the ground or rises above 180 m, the top of the wind data. Code: `src/stage_3/`.
%[text] **Wind data.** Hourly wind speed and direction at 10, 80, 120 and 180 m above ground come from the Open-Meteo historical forecast API for UCSD (32.88° N, 117.23° W) on 18-19 November 2025 (`data/wind_data.csv`, 48 hours; see `historical_forecast_api.txt`). `load_api.m` reads the CSV. `process_wind_data.m` converts the meteorological direction $\\phi$ (the direction the wind comes *from*) into components $w\_x = -s\\sin\\phi$ and $w\_z = -s\\cos\\phi$, with no vertical wind. `interpolate_wind.m` interpolates bilinearly in time and altitude, and holds the wind constant below 10 m and above 180 m. The launch time is 12:00 PST on 18 November 2025.
wind_raw = load_api(fullfile(cfg.data, 'wind_data.csv'), ["18T00", "19T23"]);
wind = sortrows(process_wind_data(wind_raw), 'time');
launch_time = datetime(2025, 11, 18, 12, 0, 0, 'TimeZone', 'America/Los_Angeles');

alt = 0:0.5:30;
W = zeros(3, numel(alt));
for j = 1:numel(alt)
    W(:, j) = interpolate_wind(launch_time, alt(j), wind);
end

figure('Color', 'w');
plot(W(1, :), alt, 'LineWidth', 1.5);
hold on;
plot(W(3, :), alt, 'LineWidth', 1.5);
grid on;
xlabel('Wind velocity (m/s)');
ylabel('Altitude y (m)');
legend('w_x (East)', 'w_z (North)', 'Location', 'best');
title('Wind at launch time (12:00, 18 Nov 2025)');
%[text] At launch the wind near the ground is about 2.7 m/s from the west-southwest ($243^\\circ$), so it blows toward the east-northeast. Its direction is about $27^\\circ$ from East, while the target is at $45^\\circ$, so it is partly a tailwind and partly a crosswind that pushes the ball toward the East side of the target line.
%[text] **Method.** The unknowns are $\\theta$, $\\psi$ and the flight time $T$. The three equations are that the position at time $T$ equals the target: $\\mathbf{r}(T;\\theta,\\psi) - \\mathbf{r}\_T = \\mathbf{0}$. `find_launch_angles_3d.m` solves this $3\\times3$ system with `fsolve` (trust-region-dogleg, tolerances $10^{-10}$), using $\\ln T$ as the variable so that $T$ stays positive. Initial guesses come from the drag-free Stage 1 formula with horizontal distance $\\sqrt{x\_T^2 + z\_T^2}$ and azimuth $\\mathrm{atan2}(z\_T, x\_T) = 45^\\circ$, as in `trajectory_3_main.m`. If an attempt fails, the guess is perturbed and the solver retries. A solution is accepted if the miss distance is below 1 mm and it is not a duplicate of an earlier one; the search stops after two distinct solutions. Below, the search is run for the normal drag and, as in Stage 2, for $k$ multiplied by 5 and 10 (this takes about half a minute).
hd3 = hypot(cfg.x, cfg.z);
az3 = atan2d(cfg.z, cfg.x);
disc3 = cfg.v0^4 - cfg.g * (cfg.g * hd3^2 + 2 * cfg.y * cfg.v0^2);
thetaGuess3 = atand([cfg.v0^2 - sqrt(disc3); cfg.v0^2 + sqrt(disc3)] / (cfg.g * hd3));
guess3 = [thetaGuess3, [az3; az3], hd3 ./ (cfg.v0 * cosd(thetaGuess3))];

dragMult3 = [1 5 10];
sol3 = cell(size(dragMult3));
for j = 1:numel(dragMult3)
    cfgD = cfg;
    cfgD.k = dragMult3(j) * cfg.k;
    evalc(['S3 = find_launch_angles_3d(guess3, cfgD, wind, launch_time, ', ...
        'tempdir);']);                  % hide solver output; files go to tempdir
    close(gcf);                         % convergence figure
    sol3{j} = S3(S3.accepted, :);
    for i = 1:height(sol3{j})
        fprintf('k x %2d: elevation %.4f deg, azimuth %.4f deg, T = %.4f s, miss %.1e m\n', ...
            dragMult3(j), sol3{j}.theta_deg(i), sol3{j}.azimuth_deg(i), ...
            sol3{j}.flight_time(i), sol3{j}.error_norm(i));
    end
end
%%
target3 = [cfg.x; cfg.y; cfg.z];
figure('Color', 'w');
hold on;
grid on;
colors = lines(numel(dragMult3));
hLeg = gobjects(size(dragMult3));
for j = 1:numel(dragMult3)
    cfgD = cfg;
    cfgD.k = dragMult3(j) * cfg.k;
    for i = 1:height(sol3{j})
        [~, s] = trajectory_data_3d(sol3{j}.theta_deg(i), sol3{j}.azimuth_deg(i), ...
            cfgD, wind, launch_time, [0, sol3{j}.flight_time(i)]);
        h = plot3(s(:, 1), s(:, 3), s(:, 2), 'Color', colors(j, :), 'LineWidth', 1.5);
        if i == 1
            hLeg(j) = h;
        else
            h.LineStyle = '--';
        end
    end
end
plot3(cfg.x, cfg.z, cfg.y, 'kx', 'MarkerSize', 12, 'LineWidth', 2);
xlabel('x, East (m)');
ylabel('z, North (m)');
zlabel('y, Up (m)');
legend(hLeg, compose('k x %d', dragMult3), 'Location', 'best');
title('Stage 3: trajectories with wind (solid = low shot, dashed = high shot)');
view(3);
%[text] **Results.** With the normal drag the solver finds two launch directions that hit the target with a miss below $2\\times10^{-14}$ m:
%[text] - Low shot: elevation $41.00^\\circ$, azimuth $45.11^\\circ$, flight time 0.48 s.
%[text] - High shot: elevation $84.34^\\circ$, azimuth $48.49^\\circ$, flight time 3.46 s.
%[text] Both shots aim north of the direct $45^\\circ$ line to cancel the crosswind. The low shot needs only a $0.11^\\circ$ correction because it is in the air for under half a second. The high shot needs $3.49^\\circ$ because it flies seven times longer, so the crosswind acts on it for much longer. Videos: `output/videos/stage_3_trajectory_*.mp4`; the interpolated wind field is saved in `animations/stage_3_interpolation_*.csv`.
%[text] **Higher-drag test.** With $k$ multiplied by 5 the shots become $42.84^\\circ$ / $45.60^\\circ$ / 0.55 s and $82.08^\\circ$ / $54.65^\\circ$ / 2.66 s. With $k$ multiplied by 10 only the low shot is found ($45.99^\\circ$ / $46.41^\\circ$ / 0.67 s). The elevations follow the same trend as in Stage 2. In addition, more drag couples the ball more strongly to the air, so the wind pushes it further sideways and the azimuth correction grows: for the high shot it goes from $3.5^\\circ$ to $9.7^\\circ$. Drag and wind therefore have to be modelled together.
%[text] **Verification.** (1) *Against Stages 1 and 2* (`validate_stage_3_main.m`): with wind off and the target moved to the $x$-$y$ plane, Stage 3 reproduces the Stage 1 angles exactly (with $k = 0$) and the Stage 2 angles to within $4\\times10^{-6}$ degrees (with drag). (2) *Components* (`stage3_component_validation/`): the wind conversion and interpolation return the data exactly at the nodes and a linear test field to $10^{-16}$ m/s. The wind equation of motion gives the expected acceleration for still air, tailwind, headwind and crosswind. (3) *End to end*: each solution, integrated forward again, lands on the target to $10^{-14}$ m. The saved results of these checks are read below.
V3 = readtable(fullfile(cfg.data, 'stage_3_angle_validation.csv'));
disp(V3(:, {'reference_stage', 'root_index', 'reference_theta_deg', ...
    'stage3_theta_deg', 'theta_difference_deg', 'passed'}));
C3 = readtable(fullfile(cfg.data, 'stage_3_validation_summary.csv'));
fprintf('%d of %d angle checks and %d of %d component/end-to-end checks passed\n', ...
    sum(V3.passed), height(V3), sum(C3.passed), height(C3));
%%
%[text] ## 5. Stage 4A: Single Puck
%[text] *(Author: ... To be written.)*
%%
%[text] ## 6. Stage 4B: Puck With Obstacles
%[text] *(Author: ... To be written.)*
%%
%[text] ## 7. Stage 4C: Many Pucks on a Tilted Podium
%[text] *Author: Jiale (Lexi X.)*
%[text] **Model.** Identical frictionless pucks move on a circular podium tilted by an angle $\\theta$. They collide elastically with the wall and with each other. Along the surface, gravity pulls them downhill with $g\_s = g\\sin\\theta$. All pucks start with the same speed in random directions. Code: `src/stage_4/scenario_c/`; all parameters are the `C_` values in `config_project.m`.
%[text] **Theory.** At steady state the speeds should follow the 2D Maxwell-Boltzmann distribution $f(v) = \\frac{v}{\\sigma^2} e^{-v^2/2\\sigma^2}$, and the density should follow the Boltzmann law $\\rho(y) \\propto \\exp(-g\_s y/\\sigma^2)$, where $y$ is the up-slope position and $\\sigma^2$ plays the role of temperature.
S = simulateScenarioC(cfg);
steady = steadyTimeC(S);
sig = sigma2C(S, cfg.C_tEq);
speed = speedDistC(S, sig.kin, cfg.C_tEq);
dens = densityC(S, cfg.C_tEq, sig.th);

fprintf('Steady state reached after about %.0f s\n', steady.tSteady);
fprintf('KS distance of speeds to Maxwell-Boltzmann: %.3f\n', speed.ksLate);
fprintf('Downhill/uphill ratio: simulation %.2f, point-puck theory %.2f\n', ...
    dens.ratioBT, dens.ratioBTth);
fprintf('Max relative energy drift: %.1e\n', max(abs(S.E - S.E(1))) / abs(S.E(1)));
%%
figure('Color', 'w');
tiledlayout(1, 2);

nexttile;
histogram(speed.vLate, 'BinEdges', speed.edges, 'Normalization', 'pdf');
hold on;
plot(speed.vv, speed.fMB, 'r', 'LineWidth', 1.5);
xlabel('Speed (m/s)');
ylabel('pdf (s/m)');
legend('simulation', 'Maxwell-Boltzmann');
title('Speed distribution');

nexttile;
semilogy(dens.yc(dens.valid), dens.rho(dens.valid), 'bo');
hold on;
semilogy(dens.yc, dens.rhoTh, 'r', 'LineWidth', 1.5);
xlabel('Up-slope position y (m)');
ylabel('Density (1/m^2)');
legend('simulation', 'Boltzmann theory');
title('Density along the slope');
%[text] **Results.** The system reaches steady state within a few seconds. The speed distribution matches Maxwell-Boltzmann (small KS distance). The density decays uphill as the Boltzmann law predicts, so pucks gather on the downhill side. The simulated profile is flatter than the point-puck theory because pucks have finite size: crowded pucks at the bottom push others uphill. With smaller pucks the simulation matches the theory (`figures/stage_4C/`, Fig. 6-7).
%[text] **Verification.** `Veri_C.m` checks energy conservation, the flat-podium limit, the single-puck limit (Scenario A), small pucks against the theory, time-step convergence, and Monte Carlo convergence (full table: `data/validation_stage_4/scenario_c/`).
V = readtable(fullfile(cfg.data, 'validation_stage_4', 'scenario_c', ...
    'stage_4C_verification.csv'));
fprintf('%d of %d verification checks passed\n', sum(V.pass), height(V));
%[text] **For Stage 5.** Aim at the downhill side (highest density) and fire after the steady-state time. Stage 5 uses `simulateScenarioC`, `steadyTimeC`, `densityC`, `puckStateAtTimeC` and `podiumToWorld`. A hit is when the centre distance is less than the puck radius plus the projectile radius.
%%
%[text] ## 8. Stage 5: Hitting a Moving Target
%[text] *(Author: ... To be written.)*
%%
%[text] ## 9. Team Reflection
%[text] *(Each member writes their own part.)*
%[text] **Daniel:** ...
%[text] **Jacob:** ...
%[text] **Emily:** ...
%[text] **Jiale:** I was responsible for Stage 4C (many pucks on a tilted podium), and I relied heavily on AI tools, each for a different job: Claude wrote most of the code, ChatGPT explained code I did not understand, and MATLAB Copilot explained error messages. To be honest, I often could not follow the code Claude produced. The program ran and the plots looked convincing, but I could not have written it myself, which is exactly the illusion of competence and comprehension debt this course warned about. Since I could not check the code line by line, I stayed the human in the loop by checking the results instead: I trusted the simulation only after it passed tests with known answers in `Veri_C.m`, including energy conservation, the flat-podium and single-puck limits, and time-step convergence. I also learned that an explanation that sounds right is not proof, so I treated the MATLAB documentation and actual test runs, not any AI's answer, as the final word. Overall, AI made a project far beyond my current level possible, but it shifted the hard part from writing code to knowing what to check, and that still depends on subject knowledge I need to build. Next time I would ask the AI to explain each part before moving on and write the simpler parts myself, so that I truly understand my own code.
%%
%[text] ## References
%[text] *(To be written.)*

%[appendix]{"version":"1.0"}
%---
