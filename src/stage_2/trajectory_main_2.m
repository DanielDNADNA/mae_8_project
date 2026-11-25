function trajectory_main()

    thisDir = fileparts(mfilename('fullpath'));
    srcDir = fileparts(thisDir);

    addpath(thisDir, srcDir);

    cfg = config_project();

    addpath(thisDir, cfg.stage_1);

    launch_thetas = theta_roots(cfg);

    for i = 1:numel(launch_thetas)
        theta = launch_thetas(i);
        [t, x_pos, y_pos] = trajectory_data_drag(theta, cfg);
        file_name = sprintf( ...
            'stage_1_trajectory_%d, %.4f, %.4f, %.4f, %.4f.mp4', i, theta(i), x_pos, y_pos, cfg.k ...
        );
        animate_trajectory(t, x_pos, y_pos, cfg.animations, file_name);
    end

end