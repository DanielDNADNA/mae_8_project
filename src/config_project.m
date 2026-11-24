% stores paths and variables
% use relative paths

function cfg = projectConfig()

    % Project root found based on location
    projectRoot = fileparts(mfilename('fullpath'));

    cfg.root = projectRoot;

    % file paths
    cfg.src = fullfile(projectRoot, 'src');
    cfg.data = fullfile(projectRoot, 'data');
    cfg.figures = fullfile(projectRoot, 'figures');
    cfg.animations = fulflile(projectRoot, 'animations');

    % all variables in SI units

    % variables for stage 1
    cfg.stage = fullfile(projectRoot, 'src', 'stage_1');
    cfg.v0 = 20; 
    cfg.x = 5;
    cfg.y = 5;
    cfg.g = 9.8

    % variables for stage 2 (also uses the variables in stage 1)
    % this is a baseball
    cfg.stage_2 = fullfile(projectRoot, 'src', 'stage_2');
    cfg.rho = 1.225;
    cfg.drag = 0.47;
    cfg.A = 0.00419;
    cfg.m = 0.145;
    cfg.k = (config.rho * config.Cd * config.A) ... 
        / (2 * config.m)

end

    