% stores paths and variables
% use relative paths

function cfg = config_project()

    % Directory containing config_project.m
    configDir = fileparts(mfilename('fullpath'));

    % Parent directory: mae_8_project
    projectRoot = fileparts(configDir);

    % file paths
    cfg.src = fullfile(projectRoot, 'src');
    cfg.data = fullfile(projectRoot, 'data');
    cfg.figures = fullfile(projectRoot, 'figures');
    cfg.animations = fullfile(projectRoot, 'animations');

    % all variables in SI units

    cfg.v0 = 20; 
    % variables for stage 1
    cfg.stage_1 = fullfile(projectRoot, 'src', 'stage_1');
    cfg.x = 5;
    cfg.y = 5;
    cfg.g = 9.8;

    % variables for stage 2 (also uses the variables in stage 1)
    % this is a baseball

    % rho = 1.225
    cfg.stage_2 = fullfile(projectRoot, 'src', 'stage_2');
    cfg.rho = 1.225;
    cfg.drag = 0.47;
    cfg.A = 0.00419;
    cfg.m = 0.145;
    cfg.k = (cfg.rho * cfg.drag * cfg.A) ... 
        / (2 * cfg.m);

    % for use in stage 5 only
    cfg.projectile_radius = sqrt(cfg.A / pi);

    % Not yet integrated into stage 2: 
    % ODE solver configuration
    cfg.solver.RelTol = 1e-8;
    cfg.solver.AbsTol = 1e-10;
    cfg.solver.MaxStep = 0.01;

    % Simulation time horizon
    cfg.solver.tMax = 30;

    % Desired output sampling interval
    cfg.solver.dtOutput = 0.01;

    % Launch angle sweep (degrees)
    % purpose: finds a bound of theta where the error changes signs; critical for root finder
    cfg.angleSweep.minDeg = 0.5;
    cfg.angleSweep.maxDeg = 89.5;
    cfg.angleSweep.stepDeg = 0.5;

    cfg.stage_3 = fullfile(projectRoot, 'src', 'stage_3');
    % allows replication of stage_1
    cfg.use_wind = true;
    % ground level; perpendicular to x
    cfg.z = 5;


        %% STAGE 4 - Scenario B

    cfg.stage_4 = fullfile(projectRoot,'src','stage_4');

    % Arena
    cfg.arenaR = 10;
    cfg.puckR = 0.2;

    % Simulation
    cfg.dt = 0.01;
    cfg.T = 500;

    % Animation
    cfg.animationSpeed = 20;
    cfg.renderEvery = 100;

    % Initial conditions
    cfg.initialPos = [-5;0];
    cfg.stage4Speed = 4;
    cfg.stage4Theta = deg2rad(27);

    % Fixed obstacles
    cfg.obstacles = [
         0    0    1.5;
        -3    4    1.0;
         4   -2    1.2;
         3    5    0.8
    ];

    %% STAGE 4 - Scenario C (multiple pucks on a tilted podium)
    % Independent of Scenarios A and B: every Scenario C value is here
    % (names start with C_). From Stages 1-3 it uses only g, A, x, y, z.
    % Podium frame: origin at the podium centre, x across the slope,
    % y up the slope (downhill = -y).

    cfg.stage_4C = fullfile(projectRoot, 'src', 'stage_4', 'scenario_c');

    % Podium and pucks
    cfg.C_arenaR = 1.0;          % podium radius [m]
    cfg.C_puckR = 0.05;          % puck radius [m]
    cfg.C_numPucks = 40;         % number of pucks
    cfg.C_v0 = 1.0;              % initial speed of every puck [m/s], random directions
    cfg.C_tiltDeg = 5;           % podium tilt [deg]; along-slope gravity = g*sind(C_tiltDeg)
    cfg.C_startGap = 2.05;       % min. start distance between puck centres [puck radii]
    cfg.C_maxTries = 1e6;        % give up placing pucks after this many random tries

    % Simulation
    cfg.C_T = 300;               % simulated time [s]
    cfg.C_dt = 0.002;            % time step [s]
    cfg.C_recDt = 0.05;          % recording interval [s] (multiple of C_dt)
    cfg.C_tEq = 100;             % statistics use t >= C_tEq [s]
    cfg.C_seed = 1;              % random seed (start positions and directions)
    cfg.C_maxStepFrac = 0.5;     % warn if a puck can move more than this many radii per step

    % Puck-size study
    cfg.C_sizeRatios = [0.01 0.03 0.05 0.08];   % C_puckR/C_arenaR values
    cfg.C_sizeT = 200;           % run time for each size [s]
    cfg.C_sizeTEq = 50;          % statistics use t >= C_sizeTEq [s]
    cfg.C_sizeSeed = 100;        % size run k uses seed C_sizeSeed + k
    cfg.C_sizeBinsY = 20;        % bins along the slope for the size study

    % Speed distribution
    cfg.C_tShow = 20;            % speed-vs-time map covers 0..C_tShow [s]
    cfg.C_window = 0.5;          % time window for each speed histogram [s]
    cfg.C_snapTimes = [0 0.5 1 2 4 8 16];   % start times of speed snapshots [s]
    cfg.C_speedRange = 4.5;      % speed axis goes to C_speedRange*sigma
    cfg.C_speedBins = 30;        % bins for speed histograms
    cfg.C_speedMapBins = 40;     % bins for the speed-vs-time map
    cfg.C_ksNoise = 1.36;        % KS noise level = C_ksNoise/sqrt(samples) (95% level)

    % Density
    cfg.C_nBinsY = 30;           % bins along the slope (1D profile)
    cfg.C_nBins2D = 36;          % bins per side (2D map)
    cfg.C_fitRange = 0.9;        % straight-line fit uses |y| < C_fitRange*Re
    cfg.C_edgeCells = 0.75;      % drop 2D cells within this many cell widths of the wall
    cfg.C_theoryGrid = 4001;     % integration points for the theory curves
    cfg.C_plotGrid = 400;        % points for smooth curves in figures
    cfg.C_ratioCut = 0.5;        % downhill/uphill ratio compares y < -C_ratioCut*Re with y > C_ratioCut*Re

    % Steady-state detection
    cfg.C_steadyWindow = 1;      % window length [s]
    cfg.C_steadySmooth = 5;      % moving average over this many windows
    cfg.C_steadyKsFactor = 1.5;  % KS must fall below this factor x late-time level
    cfg.C_steadyKeTol = 0.05;    % kinetic energy within this fraction of late-time level
    cfg.C_steadyRefFrac = 0.5;   % late-time level = average over the last C_steadyRefFrac of the run

    % Placement in the Stage 3 world frame (x East, y Up, z North), for Stage 5
    cfg.C_center = [cfg.x; cfg.y; cfg.z];              % podium centre = Stage 3 target [m]
    cfg.C_downhillAzimuthDeg = atan2d(-cfg.z, -cfg.x); % downhill faces the launcher [deg]

    % Hit test (Stage 5): hit if centre distance < C_puckR + C_projectileR
    cfg.C_projectileR = sqrt(cfg.A / pi);   % projectile radius from Stage 2 area [m]
    cfg.C_aimGrid = 25;          % aim points per side for the hit-probability map
    cfg.C_aimSigma = 0;          % aiming error (std. dev.) on the podium [m]
    cfg.C_hitModelGrid = 81;     % points per side to integrate the theory hit model

    % Animation
    cfg.C_animT = 20;            % animate the first C_animT seconds
    cfg.C_animStride = 2;        % use every C_animStride-th record
    cfg.C_animView = '2d';       % '2d' podium frame or '3d' Stage 3 world frame
    cfg.C_frameRate = 30;        % video frame rate (same as Stages 1-3)
    cfg.C_puckPolygon = 24;      % points drawn per puck outline
    cfg.C_animTrack = 1;         % puck whose path is drawn
    cfg.C_exportDPI = 200;       % resolution of exported PNG figures
    cfg.C_axisPad = 0.05;        % animation axis padding, fraction of the plotted size (as Stage 3)
    cfg.C_mapColorMax = 2;       % speed-vs-time map colour scale up to C_mapColorMax x MB peak
    cfg.C_histYMax = 1.8;        % speed histogram y-axis up to C_histYMax x MB peak
    cfg.C_errBand = 2;           % convergence plots show +- C_errBand standard errors

    % Tests (smoke_test_C.m and Verifications/Veri_C.m)
    cfg.C_smokeT = 6;            % smoke test run time [s]
    cfg.C_smokeN = 12;           % smoke test number of pucks
    cfg.C_smokeTEq = 2;          % smoke test statistics start [s]
    cfg.C_smokeAimY = 0.5;       % smoke test aims at y = +-C_smokeAimY*Re
    cfg.C_smokeXY = [0 0.3 -0.2; 0 0.4 -0.7];   % frame test points [x; y], fractions of Re
    cfg.C_smokeTol = struct( ... % smoke test pass limits
        'energy', 1e-9, 'roundoff', 1e-12, 'minGap', 0.9, 'mapSum', 0.5);
    cfg.C_veriT = 100;           % run time for V1, V2, V4, V5 [s]
    cfg.C_veriTEq = 30;          % statistics start for V2, V4, V5, V6 [s]
    cfg.C_veriOneT = 60;         % V3 single-puck run time [s]
    cfg.C_veriOneX0 = 0.5;       % V3 start radius [fraction of Re]
    cfg.C_veriOneAngleDeg = 45;  % V3 launch angle from the radial direction [deg]
    cfg.C_veriOneDtFactor = 10;  % V3 uses C_dt / C_veriOneDtFactor
    cfg.C_veriSmallRatio = 0.01; % V4 C_puckR/C_arenaR
    cfg.C_veriSmallSeed = 11;    % V4 random seed
    cfg.C_veriAimY = -0.6;       % V6 aim point y [fraction of Re]
    cfg.C_veriTol = struct( ...  % pass if |value - expected| <= tolerance
        'energy', 1e-9, 'flatSigma', 1e-9, 'flatMeanY', 0.05, ...
        'flatRatio', 0.15, 'flatKS', 0.03, 'oneSpeed', 1e-9, ...
        'oneL', 0.02, 'oneRadius', 0.02, 'smallSigma', 0.04, ...
        'smallSlope', 0.10, 'smallMeanY', 0.03, 'smallRatio', 0.15, ...
        'dtSigma', 0.05, 'dtMeanY', 0.05, 'hitConv', 0.05, 'hitConvSE', 4);
    % V6 passes if |p(half the shots) - p(all)| <= max(hitConv, hitConvSE * std. error)

    %% Stage 5 
    
    cfg.launcher_hori_dist = 3.0; % Horizontal distance of the launcher to the podium.  
    cfg.launcher_vert_dist = 5.0; % Vertical distance of the launcher to the podium
    cfg.bearing_deg = 90; % Determines one which side of the arena the launcher is

    cfg.stage5.scenario = "C";  % "A", "B", or "C"
    cfg.stage5.maxFlightTime = 10;

    cfg.monteCarlo_seed = 1964; % Arbitrary random seed. Static

    cfg.stage5.puckTimeStep = 0.01;  % Scenario B puck simulation timestep [s]

    cfg.monteCarlo_theta_values = [78 82 86 90];
    cfg.monteCarlo_azimuth_values = 240:10:300;

    cfg.monteCarlo_num_shots = 50; % Arbitrary number of shots --- will be tested
    cfg.monteCarlo_fire_time_range = [0, 100]; 

    % Optional convergence analysis
    % Empty means only return the final results.
    cfg.monteCarlo_checkpoint_interval = [10]; 

    cfg.monteCarlo_num_valid_trajectories = 30;
    cfg.monteCarlo_max_attempts = 1500;

    % Root-centered launch-angle exploration

    cfg.monteCarlo_theta_range_deg = 10;
    cfg.monteCarlo_theta_step_deg = 2;

    cfg.monteCarlo_azimuth_range_deg = 20;
    cfg.monteCarlo_azimuth_step_deg = 5;

    % Calibration accuracy
    cfg.monteCarlo_calibration_tolerance_m = 0.01;

    cfg.arena_rad = 10;
    cfg.puck_rad = 0.20;
    cfg.arena_center = [5; 5; 5];
    cfg.puck_v0 = 4;
    cfg.puck_deg0 = 27;

    cfg.puck_initial_pos = [-5; 0]; % Initial position relative to arena center [m]
    cfg.puck_bounce_max = 200;      % Maximum number of wall collisions

    % Columns: [u, v, radius, height]
    cfg.obst = [
        -3.0, -1.0, 0.75, 1.0;
        2.0,  1.5, 0.60, 0.8;
        0.0, -3.0, 0.50, 1.2
    ];

    %% Stage 5 — Scenario C configuration

    cfg.stage5.scenarioC.arenaRadius = 1.0;
    cfg.stage5.scenarioC.puckRadius = 0.05;

    cfg.stage5.scenarioC.numPucks = 40;
    cfg.stage5.scenarioC.initialSpeed = 1.0;

    cfg.stage5.scenarioC.podiumTiltDeg = 5;
    cfg.stage5.scenarioC.downhillAzimuthDeg = 0;

    cfg.stage5.scenarioC.initialSpacingFactor = 2.05;
    cfg.stage5.scenarioC.maxPlacementAttempts = 1e6;

    cfg.stage5.scenarioC.simulationTimeStep = 0.002;
    cfg.stage5.scenarioC.recordTimeStep = 0.05;

    cfg.stage5.scenarioC.simulationDuration = 300;
    cfg.stage5.scenarioC.randomSeed = 1;

    cfg.stage5.scenarioC.gravity = 9.81;

    %% Scenario C statistical ensemble

    cfg.stage5.scenarioC.numEnsembleRealizations = 20;
    cfg.stage5.scenarioC.ensembleSeed = 1001;

    cfg.stage5.scenarioC.occupancyTimeSampleStep = 0.05;
    cfg.stage5.scenarioC.occupancyGridStep = 0.025;
    cfg.stage5.scenarioC.occupancyTimeBinWidth = 1.0;
end

    
