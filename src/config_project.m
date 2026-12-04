% stores paths and variables
% use relative paths

function cfg = projectConfig()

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
    
end

    
