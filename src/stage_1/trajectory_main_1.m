function trajectory_main_1()

    thisDir = fileparts(mfilename('fullpath'));
    srcDir = fileparts(thisDir);

    addpath(thisDir, srcDir);
    config = config_project();

    x = config.x;
    y = config.y;
    v0 = config.v0;
    animations_dir = config.animations;

    theta = launch_angle(v0, x, y);

    if all(isnan(theta))
        disp('No launch angles can reach the target')
        return
    end

    if numel(theta) > 1
        fprintf("Multiple launch angles identified.\n")
    end

    for i = 1:numel(theta)

        fprintf("Launch angle: %.4f\n", rad2deg(theta(i)));

        [t, x_pos, y_pos] = trajectory_data(theta(i), v0, x);

        filename = sprintf( ...
            'stage_1_trajectory_%d, %.4f, %.4f, %.4f.mp4', i, theta(i), x, y ...
        );

        animate_trajectory(t, x_pos, y_pos, animations_dir, filename);

    end
end