# Stage 4 Scenario C: multiple pucks on a tilted podium

Run `scenarioC_main.m` for the full analysis, `smoke_test_C.m` for a quick
check that everything runs, and `Verifications/Veri_C.m` for the
verification checks.

## Parameters: all in `src/config_project.m`

Every number Scenario C uses is set in `src/config_project.m`; no other
file defines a value. Change it there and every function, figure,
animation and test follows.

- From Stages 1-3 it uses only `g`, `A` (projectile radius
  `C_projectileR = sqrt(A/pi)`) and `x`, `y`, `z` (podium centre
  `C_center` = Stage 3 target; downhill faces the launcher).
- Everything else is in the block `STAGE 4 - Scenario C`, all names start
  with `C_` (`C_arenaR`, `C_puckR`, `C_numPucks`, `C_v0`, `C_tiltDeg`,
  `C_T`, `C_dt`, `C_seed`, ...).
- Scenario C does **not** use any Scenario A/B variable (`arenaR`, `puckR`,
  `dt`, `T`, `stage4Speed`, ...), so A/B and C can be changed separately.

## Functions for Stage 5

`simulateScenarioC` takes `cfg = config_project()`. Every other function
takes the simulation `S` and reads its settings from `S.cfg`.

| Function | What it gives Stage 5 |
|---|---|
| `S = simulateScenarioC(cfg, state0)` | One simulation: `S.t`, positions `S.X, S.Y`, velocities `S.VX, S.VY` (podium frame). For Monte Carlo change `cfg.C_seed` |
| `ST = steadyTimeC(S)` | `ST.tSteady`: fire only after this time |
| `sig = sigma2C(S, tEq)` | sigma^2 from kinetic energy (`sig.kin`) and point-puck theory (`sig.th`) |
| `SD = speedDistC(S, s2, tEq)` | Speed distribution vs 2D Maxwell-Boltzmann |
| `D = densityC(S, tEq, s2)` | Steady-state density `D.map` = p(x, y) and Boltzmann theory `D.mapTh` |
| `HP = hitProbabilityC(S, aimXY, tEq, s2)` | Hit probability for each aim point (hit if centre distance < `C_puckR + C_projectileR`), convergence; `s2` optional (theory estimate) |
| `st = puckStateAtTimeC(S, t)` | Puck states at any time; `st.world` gives puck centres in the Stage 3 world frame |
| `[W, B] = podiumToWorld(cfg, x, y)` | Podium point -> world (x East, y Up, z North); `B.n` is the surface normal |
| `[x, y, h] = worldToPodium(cfg, W)` | World point -> podium coordinates and height above the surface (impact when h = 0) |

Helpers: `heightTheoryC`, `ksMaxwellC`. Output: `plotScenarioC`,
`animateScenarioC` (MP4 like Stages 1-3; `C_animView = '3d'` shows the
podium in the Stage 3 world frame).

## Outputs

- `data/stage_4C_results.mat`, `data/stage_4C_summary.csv`,
  `data/stage_4C_size_study.csv`, `data/stage_4C_density_map.csv`
- `data/validation_stage_4/scenario_c/stage_4C_verification.csv` and `.png`
- `figures/stage_4C/` (PNG per figure + `stage_4C_all_figures.pdf`)
- `animations/stage_4C_pucks, <C_numPucks>, <C_puckR/C_arenaR>, <C_tiltDeg>.mp4`

## Example (Stage 5)

```matlab
cfg = config_project();
cfg.C_seed = 7;                                 % one Monte Carlo run
S   = simulateScenarioC(cfg);
ST  = steadyTimeC(S);
tFire = ST.tSteady;                             % fire after steady state
st  = puckStateAtTimeC(S, tFire + flight_time); % pucks at impact (<= cfg.C_T)
% hit if norm(projectile_position - st.world(:, j)) < cfg.C_puckR + cfg.C_projectileR
```
