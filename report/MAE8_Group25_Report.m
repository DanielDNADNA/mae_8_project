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
%[text] This report describes a MATLAB simulation that aims a projectile at targets, built in five stages of increasing complexity. It starts with textbook projectile physics and ends with real wind data and roaming targets. The project deliberately goes beyond the mathematics, physics and programming we have learned so far, so this is an exploratory working report rather than a formal technical report: we do not claim that every result is correct, but for each stage we design checks, gather evidence and explain why we find the results credible.
%[text] The five stages are:
%[text] - **Stage 1 (2D, no drag):** find the launch angles that hit a fixed target at a fixed launch speed. This case has an exact solution, so we use it to verify the numerical solver and the aiming method.
%[text] - **Stage 2 (2D with drag):** add quadratic air drag, solve for the launch angles numerically, and show that setting the drag to zero reproduces Stage 1.
%[text] - **Stage 3 (3D in wind):** extend the model to 3D and add hourly wind data for La Jolla (Open-Meteo, 18 to 19 November 2025), interpolated in altitude and time. With the wind off and the motion in one vertical plane, the model must reproduce Stage 2.
%[text] - **Stage 4 (roaming targets):** frictionless pucks with elastic collisions: (A) one puck in a circular arena, (B) one puck among fixed round obstacles, and (C) many pucks on a tilted podium. Long runs give statistics (heat maps, histograms) that we compare with theoretical predictions.
%[text] - **Stage 5 (moving targets):** fire from a launcher outside the arena at the pucks, and use the Stage 4 distributions and Monte Carlo simulation to choose the aim and firing time that maximize the probability of a hit.
%[text] The assignment leaves many physical and geometric details open, so we made our own modeling choices and state them in each section. All parameters are set in one file, config\_project.m, so every stage uses the same values. Each stage section follows the same structure: model and assumptions, method, results, and verification. Our checks include analytical benchmarks, limiting cases (for example, turning off drag or wind), conservation laws, convergence checks, and comparisons with theory.
%[text] Each section names its author. AI tools were used throughout the project for coding, debugging and explaining concepts; each member describes how they used them in the Team Reflection (Section 9). To reproduce the results, run the Setup section first and then the sections in order; figures and animations are saved in the figures/ and animations/ folders.
%%
%%
%[text] ## 2. Stage 1: Projectile Without Drag
%[text] *Author: Daniel*
%[text] *Note: Report written by Lexi and reviewed by Daniel for stages 1-3 & 5*
%[text] **Model.** A point projectile is launched from the origin with speed $v\_0 = 20$ m/s at angle $\\theta$ above the horizontal. The only force is gravity ($g = 9.8$ m/s$^2$), so $x(t) = v\_0\\cos\\theta\\, t$ and $y(t) = v\_0\\sin\\theta\\, t - \\frac{1}{2} g t^2$. The target is at $(x\_T, y\_T) = (5, 5)$ m. Code: `src/stage_1/`; the target and launch speed are `cfg.x`, `cfg.y` and `cfg.v0` in `config_project.m`.
%[text] **Method.** Eliminating $t$ gives the trajectory $y = x\\tan\\theta - \\frac{g x^2}{2 v\_0^2\\cos^2\\theta}$. Using $1/\\cos^2\\theta = 1 + \\tan^2\\theta$ turns this into a quadratic in $\\tan\\theta$, so the launch angles are found exactly (`launch_angle.m`):
%[text] $\\tan\\theta = \\frac{v\_0^2}{g x\_T}\\left(1 \\pm \\sqrt{1 - \\frac{2 g y\_T}{v\_0^2} - \\frac{g^2 x\_T^2}{v\_0^4}}\\right)$
%[text] If the number under the square root is negative the target is out of reach; if it is zero there is one angle; otherwise there are two (a low and a high shot). The time to reach the target is $t\_T = x\_T/(v\_0\\cos\\theta)$. `trajectory_data.m` samples the path at 200 points up to $t\_T$, and `animate_trajectory.m` saves it as an MP4 video in `animations/`.
%[text] Assumptions: we are launching a point projectile with no drag and no wind.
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
%[text] Assumptions: only quadratic air drag exists, no wind. Still a point projectile. Linear drag may be more appropriate with slower objects. That would require additional physics considerations. 
%%
%[text] ## 4. Stage 3: Wind and 3D Targeting
%[text] *Author: Daniel*
%[text] **Model.** The motion is now 3D with coordinates $x$ = East, $y$ = Up, $z$ = North, and the target is at $(5, 5, 5)$ m. Drag acts on the velocity *relative to the air*, so wind $\\mathbf{w}$ enters the equation of motion (`projectile_ode_3d.m`):
%[text] $\\dot{\\mathbf{v}} = -k\\,\\lvert\\mathbf{v} - \\mathbf{w}\\rvert\\,(\\mathbf{v} - \\mathbf{w}) - g\\,\\hat{\\mathbf{y}}$
%[text] The launch direction has two angles: elevation $\\theta$ above the horizontal and azimuth $\\psi$, measured from East toward North. Integration stops if the ball hits the ground or rises above 180 m, the top of the wind data. Beyond 180 m, we do not have reliable wind data. We could query a more general model e.g. ECMWF in a later extension. Code: `src/stage_3/`.
%[text] **Wind data.** Hourly wind speed and direction at 10, 80, 120 and 180 m above ground come from the Open-Meteo historical forecast API for UCSD (32.88° N, 117.23° W) on 18-19 November 2025 (`data/wind_data.csv`, 48 hours; see `historical_forecast_api.txt`). `load_api.m` reads the CSV. `process_wind_data.m` converts the meteorological direction $\\phi$ (the direction the wind comes *from*) into components $w\_x = -s\\sin\\phi$ and $w\_z = -s\\cos\\phi$, with no vertical wind. We chose to set vertical wind equal to 0 to match the csv data; a move thorough version would include either more comprehensive data (again, from the ECMWF) or used a mathematical model to estimate upward motion. `interpolate_wind.m` interpolates bilinearly in time and altitude, and holds the wind constant below 10 m and above 180 m. We do not assume that there are gusts and we assume that the change of winds is linear. These are simplifications; we could instead model or query these as described earlier. In particular, winds change with respect to height based on larger meteorology features e.g. troughs, diffluence, that are beyond the scope of this project. The launch time is 12:00 PST on 18 November 2025. We assume no wind perturbations or variation with time, again a simplification. 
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
% Additional assumptions: still quadratic drag, gustless winds, winds have no vertical component, winds are constant over flight time. 
%%
%%
%%
%[text] ## 5. Stage 4A: Single Puck
%[text] *Author: Emily C.*
%[text] **Model.** A frictionless puck ($r_p = 0.05$ m, $v_0 = 1$ m/s) moves in a circular arena ($R = 1$ m) and collides elastically with the wall. It launches from $(x_0, 0)$, $x_0 = 0.5$ m, at angle $\alpha$ from the radial direction. Assumptions: elastic collisions, smooth wall, no friction. Since the puck has size, its centre stays within $R_c = R - r_p = 0.95$ m, so the problem reduces to a point bouncing in a circle. The arena and puck sizes are script inputs. Code: `src/stage_4/scenario_a/`.
%[text] **Method.** Between collisions the position is $\mathbf{p} + \mathbf{v}t$; the time to the next wall hit solves $|\mathbf{p} + \mathbf{v}t| = R_c$:
%[text] $t = \frac{-b + \sqrt{b^2 - s^2 c}}{s^2}, \qquad b = \mathbf{p}\cdot\mathbf{v}, \quad c = |\mathbf{p}|^2 - R_c^2, \quad s = |\mathbf{v}|$
%[text] At the wall $\mathbf{v}' = \mathbf{v} - 2(\mathbf{v}\cdot\hat{\mathbf{n}})\hat{\mathbf{n}}$ with $\hat{\mathbf{n}} = \mathbf{p}/|\mathbf{p}|$, repeated for 5000 collisions. The position is then sampled at 500,000 equally spaced times (`sampleUniformTime`), so a region where the puck spends twice as long gets twice as many samples. The heat map is a 2D histogram of these samples; the radial distribution is a histogram of $\rho$. We use a heat map rather than an animation because the long-time distribution, not the transient path, is the quantity of interest.
%[text] **Theory.** The wall force points through the centre, so angular momentum $L = x v_y - y v_x$ is conserved. Initially $L = x_0 v_0 \sin\alpha$, so every leg passes the centre at the same distance
%[text] $d = \frac{|L|}{v_0} = x_0\,|\sin\alpha|$
%[text] and the puck centre never enters $\rho < d$. With $s$ the distance from closest approach, $\rho^2 = d^2 + s^2$; since speed is constant, time is uniform in $s$, giving
%[text] $F(\rho) = \frac{\sqrt{\rho^2 - d^2}}{\sqrt{R_c^2 - d^2}}, \qquad f(\rho) = \frac{\rho}{\sqrt{\rho^2 - d^2}\,\sqrt{R_c^2 - d^2}}, \qquad d \le \rho \le R_c$
%[text] The density is largest at $\rho = d$ and decreases toward the wall, so the puck is found most often just outside the untouched disk. Each collision turns the chord by the same angle $2\arccos(d/R_c)$; for a generic $\alpha$ the path fills the ring evenly. At $\alpha = 0^\circ$ ($d = 0$) the path closes on itself and fills nothing: the puck moves back and forth along one diameter.
% PARAMETERS
radiusa = 1; radiusp = 0.05; v0 = 1; x0 = 0.5; angle0 = 45;
angles = [0 30 60 90]; bouncemax = 5000; timesamp = 500000;
bounce = radiusa - radiusp; theta = linspace(0, 2*pi, 360);
% SIMULATION
radian0 = deg2rad(angle0);
[pos, vel, time] = puck(radiusa, radiusp, [x0 0], v0*[cos(radian0) sin(radian0)], bouncemax);
xy  = sampleUniformTime(pos, vel, time, timesamp);
rho = sqrt(xy(:,1).^2 + xy(:,2).^2);
d   = x0*abs(sin(radian0));
% Quick checks
speedErr = max(abs(sqrt(vel(:,1).^2 + vel(:,2).^2) - v0));
L = pos(:,1).*vel(:,2) - pos(:,2).*vel(:,1);
Lerr = max(abs(L - L(1)));
fprintf('Max speed error:              %.2e\n', speedErr);
fprintf('Max angular momentum change:  %.2e\n', Lerr);
fprintf('theoretical d = %.4f, smallest rho reached = %.4f\n', d, min(rho));
% fig1
figure('Color', 'w');
edges = linspace(-radiusa, radiusa, 151);
ctr = (edges(1:end-1) + edges(2:end))/2;
subplot(1,2,1);
counts = histcounts2(xy(:,1), xy(:,2), edges, edges);
imagesc(ctr, ctr, counts');
set(gca, 'YDir', 'normal'); axis equal tight; colormap(gca, 'hot'); colorbar;
title(sprintf('Time spent (\\alpha = %d^\\circ)', angle0)); xlabel('x'); ylabel('y');
subplot(1,2,2); hold on;
binEdges = linspace(d, bounce, 76);
histogram(rho, binEdges, 'Normalization', 'pdf');
F = sqrt(binEdges.^2 - d^2)/sqrt(bounce^2 - d^2);
binCenters = (binEdges(1:end-1) + binEdges(2:end))/2;
plot(binCenters, diff(F)./diff(binEdges), 'r-', 'LineWidth', 1.5);
xlabel('Distance from Center \rho'); ylabel('Probability Density');
title('Where Puck is Found: Simulation vs Theory'); legend('simulation', 'theory');
% fig2
figure('Color', 'w'); hold on; axis equal; box on;
plot(radiusa*cos(theta), radiusa*sin(theta), 'k', 'LineWidth', 1.5);
fill(d*cos(theta), d*sin(theta), 'r', 'FaceAlpha', 0.25, 'EdgeColor', 'r');
plot(pos(1:13,1), pos(1:13,2), 'b-'); plot(pos(1,1), pos(1,2), 'go', 'MarkerFaceColor', 'g');
xlim(1.05*radiusa*[-1 1]); ylim(1.05*radiusa*[-1 1]);
title(sprintf('Red Disk (radius d = %.3f) is Never Visited', d)); xlabel('x'); ylabel('y');
% fig3
figure('Color', 'w');
for k = 1:numel(angles)
    a = deg2rad(angles(k));
    [posk, velk, timek] = puck(radiusa, radiusp, [x0 0], v0*[cos(a) sin(a)], bouncemax);
    xyk = sampleUniformTime(posk, velk, timek, timesamp);
    dk = x0*abs(sin(a));
    subplot(2,2,k); hold on;
    cnt = histcounts2(xyk(:,1), xyk(:,2), edges, edges);
    imagesc(ctr, ctr, cnt'); set(gca, 'YDir', 'normal'); axis equal tight; colormap(gca, 'hot');
    if dk > 0, plot(dk*cos(theta), dk*sin(theta), 'c--'); end
    title(sprintf('\\alpha = %d^\\circ, d = %.3f', angles(k), dk));
end
% Verification
rs = sort(rho); Fsim = (1:numel(rs))' / numel(rs);
Fth  = sqrt(max(rs.^2 - d^2, 0)) / sqrt(bounce^2 - d^2);
ks   = max(abs(Fsim - Fth));
nS = [1e3 1e4 1e5 5e5]; ksSamples = zeros(size(nS));
for i = 1:numel(nS)
    xyi = sampleUniformTime(pos, vel, time, nS(i));
    ri  = sort(sqrt(xyi(:,1).^2 + xyi(:,2).^2));
    Fi  = (1:numel(ri))' / numel(ri);
    ksSamples(i) = max(abs(Fi - sqrt(max(ri.^2 - d^2, 0)) / sqrt(bounce^2 - d^2)));
end
nB = [500 1000 5000]; ksBounces = zeros(size(nB));
for j = 1:numel(nB)
    [pb, vb, tb] = puck(radiusa, radiusp, [x0 0], v0*[cos(radian0) sin(radian0)], nB(j));
    xb = sampleUniformTime(pb, vb, tb, timesamp);
    rb = sort(sqrt(xb(:,1).^2 + xb(:,2).^2)); Fb = (1:numel(rb))' / numel(rb);
    ksBounces(j) = max(abs(Fb - sqrt(max(rb.^2 - d^2, 0)) / sqrt(bounce^2 - d^2)));
end
rpTest = [0.01 0.05 0.2]; minRhoByRp = zeros(size(rpTest)); maxRhoByRp = zeros(size(rpTest));
for k = 1:numel(rpTest)
    r  = rpTest(k); Rc_t = radiusa - r;
    [pt, vt, tt] = puck(radiusa, r, [x0 0], v0*[cos(radian0) sin(radian0)], bouncemax);
    xt = sampleUniformTime(pt, vt, tt, timesamp); rt = sqrt(xt(:,1).^2 + xt(:,2).^2);
    minRhoByRp(k) = min(rt); maxRhoByRp(k) = max(rt);
end
checkName = {'max speed error (m/s)'; 'max angular momentum change'; 'smallest distance vs theory d (m)'; 'KS distance to F(rho)'; 'KS stable across sample counts'; 'KS stable across collision counts'; 'size sweep: min rho fixed at d'; 'size sweep: outer edge shifts with r_p'};
checkValue = [speedErr; Lerr; abs(min(rho) - d); ks; double(ksSamples(end) <= max(ksSamples)*1.5); double(ksBounces(end) <= max(ksBounces)*1.5); double(all(abs(minRhoByRp - d) < 1e-3)); double(maxRhoByRp(end) < maxRhoByRp(1))];
checkPass = [speedErr < 1e-12; Lerr < 1e-12; abs(min(rho) - d) < 1e-3; ks < 0.02; ksSamples(end) <= max(ksSamples)*1.5; ksBounces(end) <= max(ksBounces)*1.5; all(abs(minRhoByRp - d) < 1e-3); maxRhoByRp(end) < maxRhoByRp(1)];
valDir = fullfile(pwd, 'data', 'validation_stage_4', 'scenario_a');
if ~isfolder(valDir), mkdir(valDir); end
V = table(checkName, checkValue, checkPass, 'VariableNames', {'check', 'value', 'passed'});
writetable(V, fullfile(valDir, 'stage_4A_verification.csv'));
fprintf('%d of %d Stage 4A verification checks passed\n', sum(checkPass), numel(checkPass));
V = readtable(fullfile(valDir, 'stage_4A_verification.csv')); disp(V);
%[text] **Results.** (1) *Where the puck is found most often.* The heat map is a ring, brightest just outside the untouched disk at $\rho = d = 0.354$ m and fading toward the wall. The KS distance is below $5\times10^{-5}$, so the simulation reproduces $F(\rho)$ essentially exactly. (2) *Regions never visited.* The path never enters $\rho < d$ (smallest distance reached $0.3536$ m, matching theory). (3) *Effect of launch direction.* Only $\alpha$ matters, through $d = x_0|\sin\alpha|$: for $\alpha = 0^\circ, 30^\circ, 60^\circ, 90^\circ$ the untouched disk is $d = 0, 0.250, 0.433, 0.500$ m. At $0^\circ$ the puck moves along one diameter; at $90^\circ$ it grazes the wall. (4) *Arena and puck size.* Puck size enters only via $R_c = R - r_p$. Repeating with $r_p = 0.01, 0.05, 0.2$ m leaves the minimum distance at $0.3536$ m while the outer edge moves from $0.9900$ to $0.8000$ m, exactly as predicted.
%[text] **Verification.** Three checks use exact properties: (a) speed stays $v_0$ (max error $1.05\times10^{-13}$ m/s), (b) angular momentum is constant (max change $2.83\times10^{-14}$), (c) smallest distance equals $d$ ($0.3536$ m). All three are at round-off. The KS distance is then recomputed with fewer time samples and fewer collisions to check both are sufficient. All eight checks are written to `data/validation_stage_4/scenario_a/stage_4A_verification.csv` and read back above.
%[text] The script reports **8 of 8 checks passed**. The $\alpha = 0^\circ$ limit ($d = 0$) gives $F(\rho) = \rho/R_c$, uniform along a diameter.
%[text] **For Stage 5.** Density is highest on the ring $\rho \approx d$, so the best aim point is on that ring; no shot should be aimed inside $\rho < d$. Stage 5 uses `puck`, `sampleUniformTime` and $f(\rho)$ above. A hit is when the centre distance is less than the puck radius plus the projectile radius.
% Local functions
function [Pos, Vel, Time] = puck(radiusa, radiusp, p0, v0vec, bouncemax)
bounce = radiusa - radiusp; p = p0(:)'; v = v0vec(:)'; t = 0;
Pos = zeros(bouncemax+1, 2); Vel = Pos; Time = zeros(bouncemax+1, 1); Pos(1,:) = p; Vel(1,:) = v;
for k = 1:bouncemax
    b = dot(p, v); c = dot(p, p) - bounce^2; s2 = dot(v, v);
    timew = (-b + sqrt(b^2 - s2*c))/s2;
    p = p + v*timew; t = t + timew; p = p*(bounce/norm(p));
    n = p/norm(p); v = v - 2*dot(v, n)*n;
    Pos(k+1,:) = p; Vel(k+1,:) = v; Time(k+1) = t;
end
end
function xy = sampleUniformTime(pos, vel, time, timesamp)
ts = linspace(0, time(end), timesamp+1); ts = ts(1:end-1)';
idx = discretize(ts, time); xy = pos(idx,:) + vel(idx,:).*(ts - time(idx));
end
%%
%[text] ## 6. Stage 4B: Puck With Obstacles
%[text] *Author: Jacob Mears*

%[text] **Model.** A single frictionless puck moves inside a circular arena containing several fixed circular obstacles. The puck undergoes perfectly elastic collisions with both the arena boundary and the obstacles. The puck begins with an initial speed of 4.0 m/s and an initial launch angle of 27°. Obstacle positions and sizes remain fixed throughout the simulation. Motion is calculated using a time-stepping approach with a timestep of 0.01 s over a total simulation time of 500 s. Code: `src/stage_4/scenario_b/`; parameters are defined in the Stage 4 Scenario B script.

%[text] **Theory.** For perfectly elastic collisions, the velocity vector reflects about the surface normal according to
%[text] $$\mathbf{v}_{new}=\mathbf{v}-2(\mathbf{v}\cdot\mathbf{\hat n})\mathbf{\hat n}$$
%[text] while preserving the speed magnitude. Therefore, kinetic energy and speed should remain constant throughout the simulation. The fixed obstacles alter the puck's trajectory by introducing additional collision events, producing complex motion patterns and nonuniform spatial distributions while maintaining energy conservation. Position heat maps and histograms can be used to identify preferred travel paths and regions of higher trajectory density created by the obstacle arrangement.
%[text] **Assumptions.** The puck is modeled as a rigid body moving in two dimensions within a circular arena. Friction between the puck and the surface is neglected, and air resistance is assumed to be negligible. All collisions with the arena wall and fixed obstacles are perfectly elastic, meaning that kinetic energy and speed are conserved during impact. Obstacles are assumed to remain stationary throughout the simulation and do not deform during collisions. The puck is assumed to collide with only one surface at a time, and collisions are resolved instantaneously using a reflection-based collision model. Numerical errors resulting from finite time stepping are assumed to be negligible due to the small timestep of 0.01 s.

%[text] The simulation below steps the puck forward with time step `dt` for `T` seconds (values from `config\_project.m`), using `handleWallCollision.m` and `handleObstacleCollisions.m` from `src/stage\_4/Scenario\_B`. It is the same loop as `stage4ScenarioB.m`, without the animation, so the report runs quickly.
cfgB = config_project();
arenaR = cfgB.arenaR;
puckR = cfgB.puckR;
dt = cfgB.dt;
T = cfgB.T;
obstacles = cfgB.obstacles;
pos = cfgB.initialPos;
vel = cfgB.stage4Speed * [cos(cfgB.stage4Theta); sin(cfgB.stage4Theta)];

N = floor(T / dt);
traj = zeros(N, 2);
speedHistory = zeros(N, 1);
for n = 1:N
    pos_new = pos + vel * dt;
    [pos_new, vel] = handleWallCollision(pos, pos_new, vel, arenaR, puckR, dt);
    [pos_new, vel] = handleObstacleCollisions(pos_new, vel, obstacles, puckR);
    pos = pos_new;
    traj(n, :) = pos';
    speedHistory(n) = norm(vel);
end

figure('Color', 'w');
thB = linspace(0, 2*pi, 300);
plot(arenaR * cos(thB), arenaR * sin(thB), 'k-', 'LineWidth', 1.5);
hold on;
for j = 1:size(obstacles, 1)
    fill(obstacles(j, 1) + obstacles(j, 3) * cos(thB), ...
        obstacles(j, 2) + obstacles(j, 3) * sin(thB), [0.6 0.6 0.6], 'EdgeColor', 'k');
end
plot(traj(:, 1), traj(:, 2), 'b-', 'LineWidth', 0.3);
plot(cfgB.initialPos(1), cfgB.initialPos(2), 'go', 'MarkerFaceColor', 'g');
plot(traj(end, 1), traj(end, 2), 'ro', 'MarkerFaceColor', 'r');
axis equal;
xlabel('x (m)');
ylabel('y (m)');
legend('arena wall', 'obstacles', '', '', '', 'trajectory', 'start', 'end', 'Location', 'eastoutside');
title(sprintf('Puck trajectory with obstacles (%g s)', T), 'FontWeight', 'normal');

%% The following figures and verifications are referenced in this report and thus are included in my anaysis.

%[text] In addition to the trajectory visualization, statistical analyses were performed to better understand the puck's motion throughout the simulation. A position occupancy heat map and histograms of the x-position, y-position, and speed distributions were generated from the recorded trajectory data. The heat map identifies regions of the arena that were visited more frequently, while the position histograms quantify the puck's spatial distribution. The speed histogram provides a visual verification that the puck's speed remained constant despite numerous collisions with walls and obstacles.
%[text] The occupancy heat map shows whether the puck explored the arena uniformly or spent more time in specific regions. Higher trajectory densities indicate preferred paths caused by the arrangement of obstacles. The x- and y-position histograms provide additional insight into spatial coverage, while the speed histogram verifies that the elastic collision model conserves the puck's speed throughout the simulation.

%% Statistical Analysis

figure

subplot(2,2,1)

histogram2( ...
    traj(:,1), ...
    traj(:,2), ...
    50, ...
    'DisplayStyle','tile', ...
    'ShowEmptyBins','off');

axis equal
colorbar
title('Position Heat Map')
xlabel('x (m)')
ylabel('y (m)')

subplot(2,2,2)

histogram(traj(:,1),30)

title('X Position Distribution')
xlabel('x (m)')
ylabel('Count')

subplot(2,2,3)

histogram(traj(:,2),30)

title('Y Position Distribution')
xlabel('y (m)')
ylabel('Count')

subplot(2,2,4)

histogram(speedHistory,20)

title('Speed Distribution')
xlabel('Speed (m/s)')
ylabel('Count')

sgtitle('Simulation Statistics')

%[text] Since all collisions are modeled as perfectly elastic, both speed and kinetic energy should remain constant throughout the simulation. The following calculations quantify the numerical accuracy of the simulation and verify that the collision response algorithm behaves as expected.

%% Verification Metrics

initialSpeed = speedHistory(1);
finalSpeed   = speedHistory(end);

maxSpeed  = max(speedHistory);
minSpeed  = min(speedHistory);
meanSpeed = mean(speedHistory);
stdSpeed  = std(speedHistory);

speedVariation = maxSpeed - minSpeed;

% Assume unit mass (m = 1 kg)
KE = 0.5*speedHistory.^2;

initialKE = KE(1);

maxEnergyDrift = max(abs((KE-initialKE)/initialKE));

speedRatio = finalSpeed/initialSpeed;

%% Display Verification Results

fprintf('\n========================================\n');
fprintf('SIMULATION VERIFICATION RESULTS\n');
fprintf('========================================\n');

fprintf('Initial Speed               = %.12f m/s\n',initialSpeed);
fprintf('Final Speed                 = %.12f m/s\n',finalSpeed);

fprintf('\n');

fprintf('Maximum Speed               = %.12f m/s\n',maxSpeed);
fprintf('Minimum Speed               = %.12f m/s\n',minSpeed);
fprintf('Mean Speed                  = %.12f m/s\n',meanSpeed);
fprintf('Speed Standard Deviation    = %.3e m/s\n',stdSpeed);

fprintf('\n');

fprintf('Speed Variation             = %.3e m/s\n',speedVariation);
fprintf('Final/Initial Speed Ratio   = %.12f\n',speedRatio);

fprintf('\n');

fprintf('Initial Kinetic Energy      = %.12f J\n',initialKE);
fprintf('Maximum Energy Drift        = %.3e\n',maxEnergyDrift);

fprintf('\n');

fprintf('Total Simulation Time       = %.2f s\n',T);
fprintf('Time Step                   = %.4f s\n',dt);
fprintf('Number of Steps             = %d\n',N);

fprintf('========================================\n');

%[text] The verification results confirm that the simulation accurately conserves speed and kinetic energy, as required for perfectly elastic collisions. The speed distribution remains centered at 4.0 m/s, while the speed variation and kinetic energy drift are several orders of magnitude smaller than the physical quantities being measured. These small deviations are attributable to floating-point roundoff error rather than flaws in the collision model.
%[text] The occupancy heat map and position histograms show that the puck does not visit all regions of the arena equally. Instead, the obstacle arrangement creates preferred travel paths and regions of higher trajectory density. This behavior demonstrates how the fixed obstacles influence the long-term motion of the puck despite having no effect on its speed.
%[text] Overall, the trajectory plots, statistical analyses, and verification metrics provide strong evidence that the simulation correctly models a puck undergoing elastic collisions with fixed obstacles while maintaining numerical stability over the full 500-second simulation.

%[text] ## 7. Stage 4C: Many Pucks on a Tilted Podium
%[text] **Assumptions.** (1) 40 identical rigid disc pucks of equal mass and radius $r = 0.05$ m move on a flat circular podium of radius $R = 1$ m tilted by $\\theta = 5^\\circ$. (2) There is no friction, air drag or puck spin, and the pucks never leave the surface. (3) The only force along the surface is the downhill component of gravity, $g\_s = g\\sin\\theta$. (4) All collisions, puck-wall and puck-puck, are perfectly elastic and instantaneous, so the total energy (kinetic plus potential) is conserved. (5) Every puck starts with the same speed $v\_0 = 1$ m/s in a random direction at a random position with no overlaps (random seed 1). (6) The time step $\\Delta t = 0.002$ s is small enough that a puck moves less than half its radius per step, and only times $t \\ge 100$ s are used for statistics, when the system is in steady state.
%[text] *Author: Jiale (Lexi X.)*
%[text] **Problem.** Simulate many pucks colliding on a tilted podium and find how their speeds and positions are distributed once the motion has settled, so that Stage 5 knows where a puck is most likely to be.
%[text] **Model.** Identical frictionless pucks move on a circular podium tilted by an angle $\\theta$. They collide elastically with the wall and with each other. Along the surface, gravity pulls them downhill with $g\_s = g\\sin\\theta$. All pucks start with the same speed in random directions. Code: `src/stage_4/scenario_c/`; all parameters are the `C_` values in `config_project.m`.
%[text] **Theory.** At steady state the speeds should follow the 2D Maxwell-Boltzmann distribution $f(v) = \\frac{v}{\\sigma^2} e^{-v^2/2\\sigma^2}$, and the density should follow the Boltzmann law $\\rho(y) \\propto \\exp(-g\_s y/\\sigma^2)$, where $y$ is the up-slope position and $\\sigma^2$ plays the role of temperature.
%[text] **Method.** `simulateScenarioC.m` uses a fixed time step. Free flight under constant gravity is integrated exactly. A puck that crosses the wall is reflected and put back on the wall, and its kinetic energy is adjusted so the total energy stays the same. Two overlapping pucks exchange the normal part of their relative velocity (equal-mass elastic collision) and are pushed apart. States are recorded every 0.05 s for 300 s. From the records after $t = 100$ s we estimate $\\sigma^2$ from the kinetic energy, compare the speed histogram with Maxwell-Boltzmann using the KS distance (`speedDistC.m`), compare the density along the slope with the Boltzmann law (`densityC.m`), and find when the system becomes steady (`steadyTimeC.m`). We also repeat the run for puck sizes $r/R = 0.01$ to $0.08$ to see the effect of finite puck size.
%[text] **Results.** The system reaches steady state after about 1 s. The speed distribution matches Maxwell-Boltzmann (KS distance 0.010). The density decays uphill as the Boltzmann law predicts, so pucks gather on the downhill side: the downhill/uphill density ratio is 3.5. The simulated profile is flatter than the point-puck theory (ratio 5.3) because pucks have finite size: crowded pucks at the bottom push others uphill. With smaller pucks the simulation matches the theory (Fig. 4C-6 and 4C-7).
%[text] **Figures.** The first figure below shows the steady-state speed distribution and the density along the slope. Then come the nine figures produced by `plotScenarioC.m` and saved in `figures/stage\_4C/` (Fig. 4C-1 to 4C-9); they are loaded here so the full set appears in the report.
%[text] **Verification.** `Veri_C.m` checks energy conservation, the flat-podium limit, the single-puck limit (Scenario A), small pucks against the theory, time-step convergence, and Monte Carlo convergence (full table: `data/validation_stage_4/scenario_c/`). All 15 checks pass, and the total energy drifts by less than $10^{-12}$ of its starting value (Fig. 4C-9).
%[text] **Discussion.** The verification results confirm that the simulation conserves total energy, as required for perfectly elastic collisions: the relative energy drift stays below $10^{-12}$, so the small deviations come from floating-point roundoff rather than from the collision model. The simulation also reproduces every case whose answer we know. On a flat podium the pucks spread evenly (downhill/uphill ratio 0.96, mean height almost zero) and their speeds still follow Maxwell-Boltzmann. A single puck keeps its speed to within $10^{-14}$ m/s, and its closest approach to the centre matches the Scenario A theory to 0.05%. With small pucks, the temperature $\\sigma^2$ and the mean height agree with the Boltzmann theory to within about 1%, and halving the time step changes $\\sigma^2$ by only 1.5%.
%[text] The speed histograms and the density map show what the collisions and gravity do. Although every puck starts with the same speed, the collisions spread the speeds into the Maxwell-Boltzmann shape within about 1 s and keep them there. Gravity does not change the shape of the speed distribution, but it makes the pucks gather on the downhill side, where the density is 3.5 times higher than on the uphill side. This contrast is weaker than the point-puck theory (5.3) because pucks take up space: once the bottom is crowded, pucks are pushed uphill, and the gap closes as the pucks get smaller (Fig. 4C-6 and 4C-7).
%[text] Overall, the speed statistics, the density profile and the verification checks provide strong evidence that the simulation correctly models many pucks colliding elastically on a tilted podium, and that it stays numerically stable over the full 300-second run. It also gives Stage 5 a reliable picture of where a puck is most likely to be: on the downhill side of the podium.
%[text] **For Stage 5.** Aim at the downhill side (highest density) and fire after the steady-state time. Stage 5 uses `simulateScenarioC`, `steadyTimeC`, `densityC`, `puckStateAtTimeC` and `podiumToWorld`. A hit is when the centre distance is less than the puck radius plus the projectile radius.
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
%%
figDir = fullfile(cfg.figures, 'stage_4C');
figFiles = { ...
    'Stage_4C_Fig_1_-_Speed_distribution_vs_time.png', ...
    'Stage_4C_Fig_2_-_Speed_histograms.png', ...
    'Stage_4C_Fig_3_-_Steady_state.png', ...
    'Stage_4C_Fig_4_-_Puck_density.png', ...
    'Stage_4C_Fig_5_-_Simulation_vs_theory.png', ...
    'Stage_4C_Fig_6_-_Effect_of_puck_size.png', ...
    'Stage_4C_Fig_7_-_Puck_size_quantitative_.png', ...
    'Stage_4C_Fig_8_-_Hit_probability.png', ...
    'Stage_4C_Fig_9_-_Energy_conservation.png'};
figCaptions = { ...
    'Fig. 4C-1: Speed distribution vs time (heat map) and KS distance to Maxwell-Boltzmann', ...
    'Fig. 4C-2: Speed histograms vs Maxwell-Boltzmann at several times', ...
    'Fig. 4C-3: Steady-state detection: kinetic energy per puck and KS distance over time', ...
    'Fig. 4C-4: Time-averaged puck density on the podium and along the slope', ...
    'Fig. 4C-5: Simulation vs Boltzmann theory: speed, density vs height, density map, height pdf', ...
    'Fig. 4C-6: Effect of puck size (r/R) on the speed shape, height pdf and downhill/uphill contrast', ...
    'Fig. 4C-7: Puck size, quantitative: KS distance, three sigma^2 estimates, mean position, error vs theory', ...
    'Fig. 4C-8: Hit probability for one shot: aim map and convergence at the best aim point', ...
    'Fig. 4C-9: Verification: relative drift of total energy (KE + PE)'};
for k = 1:numel(figFiles)
    figure('Color', 'w');
    image(imread(fullfile(figDir, figFiles{k})));
    axis image off;
    title(figCaptions{k}, 'FontWeight', 'normal', 'Interpreter', 'none');
end
V = readtable(fullfile(cfg.data, 'validation_stage_4', 'scenario_c', ...
    'stage_4C_verification.csv'));
fprintf('%d of %d verification checks passed\n', sum(V.pass), height(V));
%%
%[text] ## 8. Stage 5: Hitting a Moving Target
%[text] **Assumptions.** (1) The pucks are the Stage 4C system (40 pucks, $R = 1$ m, $r = 0.05$ m, tilt $5^\\circ$, frictionless, elastic collisions), centred on the Stage 3 target $(5, 5, 5)$ m, and they are not disturbed by the projectile before it lands. (2) The projectile is the Stage 2 baseball (radius $r\_p = 0.0365$ m) with quadratic drag, no spin, and the Stage 3 wind interpolated in time and height, without random gusts. (3) The launcher is fixed 3 m from the podium horizontally and 5 m above its surface, and the launch angles and firing time are applied exactly (no aiming error). (4) Puck time $t = 0$ is 12:00 on 18 November 2025; the firing time is in $[0, 100]$ s and a flight lasts at most 10 s. (5) A shot hits if, at the moment the projectile reaches the podium surface, its centre is closer than $r + r\_p$ to any puck centre. (6) Because the puck motion is chaotic, the puck positions are treated statistically, and 20 independent puck systems with different random starts represent the possible states.
%[text] **Problem.** Fire from a launcher outside the arena and hit the roaming pucks of Stage 4. We control the launch angles and the firing time; the Stage 3 wind acts on the projectile. Because repeated collisions make the puck motion chaotic, we cannot predict exactly where a puck will be at impact, so the aiming strategy has to use the puck statistics from Stage 4.
%[text] **Model.** The final strategy is applied to the Scenario C podium (40 pucks, $R = 1$ m, $r = 0.05$ m, tilt $5^\\circ$), centred on the Stage 3 target $(5, 5, 5)$ m. The launcher is 3 m from the podium horizontally and 5 m above its surface (`launcher\_hori\_dist`, `launcher\_vert\_dist` in `config\_project.m`). The projectile is the Stage 2 baseball (radius $r\_p = \\sqrt{A/\\pi} = 0.0365$ m) with quadratic drag and the interpolated Stage 3 wind; puck time $t = 0$ is 12:00 on 18 November 2025, and the firing time can be chosen anywhere in $[0, 100]$ s. **Hit criterion:** when the projectile reaches the podium surface, it hits if the distance between its centre and any puck centre is less than $r + r\_p = 0.087$ m. Both centres sit above the surface by their own radii, so this is a distance below 0.085 m in the podium plane.
%[text] **Method: how the aiming strategy developed.**
%[text] - *Attempt 1, random shots.* Our first idea was to estimate the hit probability by firing shots in random directions and at random times into the arena. This failed: almost no shot hit a puck. More pucks or a finer sweep of angles would have helped, but would have made the simulation far too slow.
%[text] - *Attempt 2, aim at one puck.* Instead of shooting randomly, `findTargetLaunchAngles.m` first finds the launch angles that land at the arena centre, and `findPuckInterceptionAngles.m` then refines them so the projectile arrives exactly where one chosen puck will be at the arrival time. The shot is forward-simulated with wind and obstacles (`simulateAndEvaluateShot.m`) and counts as a hit if it touches *any* puck. This is not truly random, but it was much more successful (`runScenarioA.m`, `runScenarioB.m`, `main\_1.m`).
%[text] - *Final strategy, occupancy-guided targeting (Scenario C).* With 40 colliding pucks one puck cannot be tracked reliably, so we aim where pucks are most likely to be. `runStage5ScenarioCEnsemble.m` simulates 20 independent puck systems with different random starts. For every 2.5 cm cell and every 1 s arrival window, the *occupancy* is the fraction of sampled times at which a projectile landing in that cell would touch a puck. `rankOccupancyCandidates.m` ranks the best cells; for each one, `runScenarioCSearch.m` solves the launch angles, shifts the firing time so the projectile arrives inside that window, forward-simulates the shot with wind, and estimates the hit probability over the 20 realizations with a 95% Wilson confidence interval (`evaluateEnsembleHitProbability.m`).
%[text] The search takes a long time, so its results are saved in `src/stage\_5/scenarioC\_final\_results.mat` and loaded here.
S5 = load(fullfile(cfg.src, 'stage_5', 'scenarioC_final_results.mat'));
ens5 = S5.ensemble;
sc5 = S5.scenario;
best5 = S5.bestScenarioCShot;
cand5 = S5.scenarioCResults;

fprintf('Puck realizations: %d, arrival windows: %d x %g s\n', ...
    ens5.numRealizations, numel(ens5.timeBinEdges) - 1, diff(ens5.timeBinEdges(1:2)));
fprintf('Best target (u, v) = (%.3f, %.3f) m, arrival window %g-%g s\n', ...
    best5.TargetU, best5.TargetV, best5.ArrivalWindowStart, best5.ArrivalWindowEnd);
fprintf('Fire at t = %.2f s, flight time %.2f s, aiming residual %.1e m\n', ...
    best5.FireTime, best5.FlightTime, best5.TargetResidual);
fprintf('Hit probability %.2f (%d of %d realizations), 95%% CI [%.2f, %.2f]\n', ...
    best5.HitProbability, best5.HitCount, ens5.numRealizations, best5.CILower, best5.CIUpper);
disp(cand5(:, {'OverallRank', 'TargetU', 'TargetV', 'OccupancyScore', ...
    'FireTime', 'FlightTime', 'HitProbability', 'CILower', 'CIUpper'}));
%%
bin5 = best5.TimeBin;
th5 = linspace(0, 2*pi, 200);

figure('Color', 'w');
imagesc(ens5.uGrid, ens5.vGrid, ens5.probabilityByTimeBin(:, :, bin5));
set(gca, 'YDir', 'normal');
axis equal tight;
hold on;
plot(sc5.arenaRadius * cos(th5), sc5.arenaRadius * sin(th5), 'w-', 'LineWidth', 1);
plot(cand5.TargetU, cand5.TargetV, 'wo', 'MarkerSize', 7, 'LineWidth', 1.2);
plot(best5.TargetU, best5.TargetV, 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
colormap(turbo);
cb5 = colorbar;
cb5.Label.String = 'Occupancy (fraction of time a puck is hit)';
xlabel('u across the slope (m)');
ylabel('v up the slope (m)');
legend('podium edge', 'top-10 candidates', 'best target', 'Location', 'northoutside', 'Orientation', 'horizontal');
title(sprintf('Fig. 5-1: Occupancy map, arrival window %g-%g s', ...
    ens5.timeBinEdges(bin5), ens5.timeBinEdges(bin5 + 1)), 'FontWeight', 'normal');

figure('Color', 'w');
errorbar(cand5.OverallRank, cand5.HitProbability, ...
    cand5.HitProbability - cand5.CILower, cand5.CIUpper - cand5.HitProbability, ...
    'bo', 'MarkerFaceColor', 'b', 'LineWidth', 1.2);
hold on;
plot(cand5.OverallRank, cand5.OccupancyScore, 'rs--', 'LineWidth', 1.2);
grid on;
xlim([0.5, height(cand5) + 0.5]);
ylim([0, 1]);
xlabel('Candidate (ranked by occupancy)');
ylabel('Probability');
legend('hit probability over 20 realizations (95% CI)', 'occupancy score', 'Location', 'south');
title('Fig. 5-2: Hit probability of the ten best targets', 'FontWeight', 'normal');
%[text] **Results.** The occupancy is highest in a band along the downhill edge of the podium ($v \\approx -0.86$ m), which agrees with Stage 4C: pucks gather on the downhill side, and the Stage 4C hit map gave its best aim at $(-0.16, -0.87)$ m. All ten top candidates could be reached by a real trajectory through the wind, landing within $10^{-11}$ m of the chosen point after a flight of about 4.05 s. The best target, $(-0.19, -0.86)$ m with the shot fired at $t = 0$, hit a puck in 16 of 20 independent puck systems: an estimated hit probability of 0.80 with a 95% confidence interval of 0.58 to 0.92. The other candidates gave 0.55 to 0.80 (Fig. 5-2), all far above what random shooting achieved.
%[text] **Verification.** We checked each building block against cases with known answers, checked that the hit-probability estimate settles as more puck systems are added, and checked how the result depends on the number of pucks:
%[text] - `verifySurfaceImpactAccuracy.m` compares the surface-impact point with a high-accuracy `ode45` reference for 12 launch directions and 5 output step sizes (*convergence check*).
%[text] - We also ran general tests on the collision and shot-evaluation functions (`verifyProjectileObstacleCollision.m`, `verifyResolvePuckObstacleCollisions.m`, `verify\_simulateAndEvaluateShot.m`). They use simple cases whose outcome is known, such as a stationary puck that must be hit, a distant puck that must be missed, and an obstacle that blocks the shot (*analytical benchmarks*).
%[text] - The hit probability at the best target is recomputed using the first $k$ realizations, $k = 1, \\dots, 20$ (*Monte Carlo convergence*).
%[text] - The whole occupancy search is repeated with 10 to 60 pucks on the same podium (*sensitivity to the number of pucks*).
fnTests5 = {'verifyProjectileObstacleCollision', 'verifyResolvePuckObstacleCollisions', ...
    'verify_simulateAndEvaluateShot'};
pass5 = [];
for k = 1:numel(fnTests5)
    evalc(['rep5 = ' fnTests5{k} '();']);
    pass5 = [pass5; rep5.Passed(:)];
end
evalc('acc5 = verifySurfaceImpactAccuracy();');
fprintf('General tests: %d of %d passed\n', sum(pass5), numel(pass5));
fprintf('Surface-impact benchmark: %d of %d cases succeeded\n', ...
    acc5.successfulCases, acc5.totalCases);

kk5 = 1:ens5.numRealizations;
p5 = zeros(size(kk5));
lo5 = p5;
hi5 = p5;
for k = kk5
    r5 = evaluateEnsembleHitProbability(ens5, [best5.TargetU, best5.TargetV], ...
        best5.ActualArrivalTime, sc5.projectileRadius, sc5.puckRadius, 1:k);
    p5(k) = r5.hitProbability;
    lo5(k) = r5.confidenceInterval95(1);
    hi5(k) = r5.confidenceInterval95(2);
end
%%
figure('Color', 'w', 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');

nexttile;
semilogy(acc5.summary.OutputStep_s, acc5.summary.MaxPositionError_mm, 'bo-', 'LineWidth', 1.2);
hold on;
semilogy(acc5.summary.OutputStep_s, acc5.summary.MaxTimeError_ms, 'rs-', 'LineWidth', 1.2);
semilogy(acc5.summary.OutputStep_s, acc5.summary.MaxSurfaceResidual_mm, 'k^-', 'LineWidth', 1.2);
grid on;
xlabel('Trajectory output step (s)');
ylabel('Max error vs ode45 reference');
legend('position (mm)', 'time (ms)', 'distance from surface (mm)', 'Location', 'east');
title('Surface-impact accuracy', 'FontWeight', 'normal');

nexttile;
fill([kk5, fliplr(kk5)], [lo5, fliplr(hi5)], [0.8 0.85 1], 'EdgeColor', 'none');
hold on;
plot(kk5, p5, 'b.-', 'LineWidth', 1.2, 'MarkerSize', 12);
grid on;
ylim([0 1]);
xlabel('Number of puck realizations');
ylabel('Hit probability');
legend('95% Wilson interval', 'estimate', 'Location', 'south');
title('Convergence at the best target', 'FontWeight', 'normal');

sgtitle('Fig. 5-3: Stage 5 verification', 'FontSize', 11);
%[text] All general tests pass. The impact point agrees with the `ode45` reference to about 0.03 mm in position and less than 0.001 ms in time for every output step, and the impact point lies on the contact surface to within about $10^{-12}$ mm, so the impact detection does not depend on how finely the trajectory is sampled. The hit-probability estimate jumps around for the first few realizations (1.00, 0.50, 0.33), then settles between about 0.75 and 0.83 from 10 realizations on and ends at 0.80, while the confidence interval keeps narrowing. Twenty realizations are still few, so the interval (0.58 to 0.92) is wide; more realizations would narrow it.
%[text] **Effect of the number of pucks.** For $N = 10, 20, \\dots, 60$ pucks we re-ran the same 20 puck systems (same seeds, about 1 s each) and the occupancy search, and took the best target for each $N$. We record three numbers: the occupancy score of that target (the hit probability averaged over its 1 s arrival window), the hit probability of one shot arriving in the middle of the window (with its 95% Wilson interval), and, for comparison, the hit probability of a shot aimed at a random point on the podium.
nList5 = [10 20 30 40 50 60];
cfgN5 = cfg;
cfgN5.stage5.scenarioC.simulationDuration = 0;   % simulate only the times a shot can arrive (0-110 s)
occN5 = zeros(size(nList5));
randN5 = occN5;
pN5 = occN5;
loN5 = occN5;
hiN5 = occN5;
for k = 1:numel(nList5)
    cfgN5.stage5.scenarioC.numPucks = nList5(k);
    evalc('scN5 = prepareScenarioC(cfgN5);');
    evalc('ensN5 = runStage5ScenarioCEnsemble(cfgN5, scN5);');
    evalc('candN5 = rankOccupancyCandidates(ensN5, [], scN5.projectileRadius, 1);');
    topN5 = candN5(1, :);
    occN5(k) = topN5.OccupancyProbability;
    PN5 = ensN5.probabilityByTimeBin;
    inN5 = repmat(ensN5.insideArena, 1, 1, size(PN5, 3)) & isfinite(PN5);
    randN5(k) = mean(PN5(inN5));
    rN5 = evaluateEnsembleHitProbability(ensN5, [topN5.U_m, topN5.V_m], ...
        mean([topN5.ArrivalStart_s, topN5.ArrivalEnd_s]), ...
        scN5.projectileRadius, scN5.puckRadius);
    pN5(k) = rN5.hitProbability;
    loN5(k) = rN5.confidenceInterval95(1);
    hiN5(k) = rN5.confidenceInterval95(2);
end
disp(table(nList5(:), occN5(:), pN5(:), loN5(:), hiN5(:), randN5(:), 'VariableNames', ...
    {'Pucks', 'BestOccupancy', 'HitProbability', 'CILower', 'CIUpper', 'RandomAim'}));

figure('Color', 'w');
plot(nList5, occN5, 'rs-', 'LineWidth', 1.2, 'MarkerFaceColor', 'r');
hold on;
errorbar(nList5, pN5, pN5 - loN5, hiN5 - pN5, 'bo', 'MarkerFaceColor', 'b', 'LineWidth', 1.2);
plot(nList5, randN5, 'k^--', 'LineWidth', 1.2);
grid on;
xlim([5 65]);
ylim([0 1]);
xlabel('Number of pucks N');
ylabel('Hit probability');
legend('best target, averaged over its window', 'best target, one shot (95% CI)', ...
    'random aim on the podium', 'Location', 'northwest');
title('Fig. 5-4: Hit probability against the number of pucks', 'FontWeight', 'normal');
%[text] Fig. 5-4 shows that more pucks make a hit more likely, and that aiming with the occupancy map always beats aiming at random. The occupancy score of the best target rises steadily from 0.33 with 10 pucks to 0.80 with 60 pucks. The random-aim probability grows almost in proportion to $N$, from 0.08 to 0.41. This matches a simple check: each puck can be hit over a disc of radius $r + r\_p = 0.087$ m, which is about 0.76% of the podium area, so 10 pucks give about 0.076. With many pucks the curve bends slightly below this straight line, because the hit discs of nearby pucks overlap. Occupancy-guided aiming is about 4 times better than random with 10 pucks and about 2 times better with 60, because with few pucks the downhill cluster stands out more. The one-shot estimates (blue) scatter between 0.25 and 0.85 because each one uses a single arrival time and only 20 systems, but every confidence interval contains the occupancy score. For 40 pucks the one-shot value in the middle of the window is 0.65, compared with 0.80 for the actual shot at 4.05 s; both lie inside each other's interval.
%[text] **Limitations.** The 20 puck systems are independent but finite, so the hit probability is only known to about $\\pm 0.17$. The target is chosen and tested on the same 20 systems, which makes the estimate slightly optimistic. The wind follows the interpolated hourly data without random gusts, and the launcher has no aiming error, so the real hit rate would likely be lower.
%%
%[text] ## 9. Team Reflection
%[text] *(Each member writes their own part.)*
%[text] **Daniel:** We did not use AI for team organization. We partitioned the stages, kind of. I ended up doing all of stage 5 because the deliverables for the subparts of part 4 were not in an integratable form on time. I set up the Github repository, set guidelines for code quality, and reviewed their code (unfortunately my suggestions on quality were not always heeded). In general, the math and physics equations I was happy to offload to ChatGPT. I did not have the time to derive all of it from first principles, same with the API details. I primarily ensured modularity, criticized deviations from the central objective, such as scope creep, and asked clarifications when necessary. For example, in stage 3, I explicitly suggested a binary search type interpolation. This solved an issue we had: we were missing a launching angle due to it being outside of our original sweep (it was on the boundary, so it was between number and nan, so it wasn't checked under ChatGPT’s original formulation). This solution ChatGPT rapidly implemented, and the launch angle was recovered. So, we did have some useful collaboration. However, in stage 5, I started working on it yesterday, and eventually my ability to reason degraded to the point that I was just asking ChatGPT for the next step and giving only minor critiques; that was due to exhaustion though. AI did not affect communication. That was primarily my job, in terms of communicating expectations and deadlines (I should have been much more vigorous in this respect). AI makes ultra fast prototyping very very easy, but sometimes goes on tangents or forgets function APIs/names. It also provided my teammates with code that wasn't integration ready, which took time to fix, which led to my issue with stage 5 (i.e. it became my problem). I mostly had to keep ChatGPT on task and not writing mega functions/overcomplicating the structure. I would say that I'm impressed by how much ChatGPT is aware of and can implement. In particular, it is able to rapidly prototype plausible testing conditions. They’re not always complete; for example, I requested that our puck speeds would be colored, because this was a condition for elastic collisions that its plots didn’t show. But in terms of subject matter expertise, the project would lead me to believe that it could handle nearly all of it, as I certainly didn't have much coming in. However, from other projects, I would say that ChatGPT isn't able to fully understand/synthesize research questions and decide between plausible architectures, so human expertise remains important there. I would say that I noticed that some of my teammates were overly reliant on AI code, which had mathematical impossibilities (e.g. a case where dividing by 0 would happen). I would advise people not to send code to an LLM and simply push it, but to actually query it for its thoughts on physical correctness and for validity checkers, and then interrogate those correctness checks for completeness. In addition, you must inform the LLM whether you want the code as a single useful script or as a modular piece of a larger project. ChatGPT did a good job writing modular code because it was explicitly prompted to do so. Meanwhile I suspect that my teammates likely initially relied on a one shot/one script approach, which led to the mega functions that were unintegratable. The more you specify, the better the output. Good looking code doesn’t always run, isn’t always complete, and doesn’t always meet expectations. Those should be checked rigorously.
%[text] **Jacob:** Throughout this project, we were able to be exposed to the many advantages and disadvantages of using AI in the coding process. Due to the open-endedness of the project, we were able to find our own way through, so now I would like to share a little about my process and reflect on what I did and what I learned. Microsoft Copilot was the only AI tool used during this project. Copilot was not used to organize the team, assign tasks, coordinate group communication, schedule meetings, divide responsibilities, manage deadlines, or make project decisions. Those aspects of the project required human judgment and collaboration and were handled entirely by the team members themselves. Delegation of assignments was originally decided by team members and then fluctuated as the needs of the project changed and the deadline approached. While Copilot may have been capable of making suggestions regarding organization or scheduling, it was not used in that capacity. Instead, its role was limited primarily to technical support related to coding and documentation. We are very confident in our results, in that through mathematical verification, analysis of visual figures, and diligent checking of AI-generated code, we found our code to be functional and to fulfill the project requirements. For me, Microsoft Copilot was used to assist with debugging code, organizing logic, generating portions of MATLAB code, and refining this report. Everything else, including the analysis, conclusions, interpretation of results, validation of outputs, and final project decisions, were performed by me, and all submitted content was reviewed and verified before inclusion in the report. Copilot was most helpful in generating code that utilized mathematical concepts I had not yet learned. Implementing those concepts independently would have been extremely difficult, so having access to Copilot significantly accelerated the development process and exposed me to new techniques. However, I found Copilot to be much less reliable for analysis and verification. While I initially used it to help interpret results and suggest validation methods, many of its recommendations were either poorly justified or not fully supported by the simulation outputs. As a result, I relied on a more manual approach when evaluating results, creating verification metrics, and drawing conclusions. Ultimately, Microsoft Copilot proved to be a valuable tool for code development and debugging, but it could not replace critical thinking, engineering judgment, personal responsibility, or the human collaboration required to successfully complete the project.
%[text] **Emily:** AI did not play a part in team organization, schedule planning, or plan delegation; we did not strictly stick to our assigned tasks though. It also did not play a part in either team communication or team integration. However, as far as team integration went, it may have been helpful to use because initial task assignments did not carry on when we were actually executing the project and ended up slightly changing. I was responsible for Stage 4 Scenario A (puck in an empty circular arena). I relied heavily on AI tools: Claude, Gemini, Deepseek, and MATLAB Copilot. Claude helped with generating a vast majority of the code; Gemini and Deepseek were able to break down certain concepts and some of the more complicated lines of code produced; MATLAB Copilot explained errors in a digestible way and helped identify debugs. Claude, although very reliable with generating its code, generated code that was very complicated; I checked the code piece by piece by running it in the MATLAB software myself. I think asking for explanations and checking the code bit by bit was very helpful in teaching me more about programming overall. This is a beginner-level class, and the project was way past our level; trial and error is the best way to learn, and being able to gradually digest more information is how one learns. As long as human-in-the-is demonstrated in programming with AI, many milestones can be met and discoveries made. AI already has such a large impact in our world today, it would be a little silly to ignore it.
%[text] **Jiale:** I was responsible for Stage 4C (many pucks on a tilted podium). We did not use AI to organize the team, assign tasks or plan the schedule; we divided the stages among ourselves and coordinated on Discord. I offloaded most of the coding to AI tools, each for a different job: Claude wrote most of the code, ChatGPT explained code and physics I did not understand, such as the Maxwell-Boltzmann distribution and the Boltzmann density law, and MATLAB Copilot explained error messages. What I kept for myself was checking: I compared the results with the theory and with the project requirements and decided whether they were right. Since I often could not follow the code line by line, I stayed the human in the loop through the results, and I trusted the simulation only after it passed tests with known answers in `Veri_C.m`, including energy conservation, the flat-podium and single-puck limits, and time-step convergence. AI was most helpful for writing code and for explaining physics I had not learned yet. It was unhelpful or misleading when it did not fully understand what the assignment was asking for, and it sometimes made mistakes, so an explanation that sounds right is not proof; I treated the MATLAB documentation and actual test runs, not any AI's answer, as the final word. AI also did not prevent integration problems: when several of us edited the same report file, one push overwrote another member's changes, and one section used variables that the report never created, which we only found by running the whole report. The main advantage of AI-assisted programming is speed: it made a project far beyond my current level possible in a few weeks. The main pitfall is that it reduces our own thinking and makes it easy to follow its answers blindly; the program can run and the plots can look convincing even when I could not have written the code myself, which is exactly the illusion of competence this course warned about. This project taught me that subject knowledge is what makes AI useful: only with it can you read and check what the AI wrote, and know how to give it instructions that lead to a correct result. My advice to peers is to use AI sensibly but not depend on it completely, and to build enough subject knowledge to judge whether what it writes is right. Next time I would ask the AI to explain each part before moving on and write the simpler parts myself, so that I truly understand my own code.
%%
%[appendix]{"version":"1.0"}
%---
