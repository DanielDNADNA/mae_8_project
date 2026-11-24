
function trajectory_main():

    thisDir = fileparts(mfilename('fullpath'));
    srcDir = fileparts(thisDir);

    addpath(thisDir, srcDir);
    config = config_project();

    g = config.g;
    v0 = config.v0;
    xT = config.x;
    yT = config.y;
    k = config.k

    theta = fzero(@(theta) target_error(theta, g, v0, xT, yT, k), ...
              [deg2rad(30), deg2rad(35)]);

end