function cfg = projectConfig()

    % Project root found based on location
    projectRoot = fileparts(mfilename('fullpath'));

    cfg.root = projectRoot;

    cfg.src = fullfile(projectRoot, 'src');
    cfg.data = fullfile(projectRoot, 'data');
    cfg.figures = fullfile(projectRoot, 'figures');

    cfg.stage4 = fullfile(cfg.src, 'Stage 4');
