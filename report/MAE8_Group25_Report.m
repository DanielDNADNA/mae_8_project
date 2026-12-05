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
%[text] *(Author: ... To be written.)*
%%
%[text] ## 3. Stage 2: Projectile With Drag
%[text] *(Author: ... To be written.)*
%%
%[text] ## 4. Stage 3: Wind and 3D Targeting
%[text] *(Author: ... To be written.)*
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
%[text] **Jiale:** ...
%%
%[text] ## References
%[text] *(To be written.)*

%[appendix]{"version":"1.0"}
%---
