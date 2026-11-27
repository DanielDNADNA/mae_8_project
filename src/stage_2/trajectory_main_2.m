function trajectory_main_2()

    thisDir = fileparts(mfilename('fullpath'));
    srcDir = fileparts(thisDir);

    addpath(thisDir, srcDir);

    cfg = config_project();

    addpath(thisDir, cfg.stage_1);

    launch_thetas = launch_angle_drag(cfg);

    for i = 1:numel(launch_thetas)
        theta = launch_thetas(i);
        fprintf('Launch angle: %.4f degrees\n', rad2deg(theta));
        [t, x_pos, y_pos] = trajectory_data_drag(theta, cfg);
        file_name = sprintf( ...
            'stage_2_trajectory_%d, %.4f, %.4f, %.4f, %.4f.mp4', i, theta, cfg.x, cfg.y, cfg.k ...
        );
        animate_trajectory(t, x_pos, y_pos, cfg.animations, file_name);
    end

end