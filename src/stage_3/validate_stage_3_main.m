
%% Stage 3: Validation Against Stages 1 and 2

clear;
clc;
close all;

%% 1. Project setup

stage3_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(stage3_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));

cfg = config_project();

% Verify stage directories.
if ~isfield(cfg, 'stage_2') || ~isfield(cfg, 'stage_3')
    error('Configuration must contain cfg.stage_2 and cfg.stage_3.');
end

if ~isfolder(cfg.stage_2) || ~isfolder(cfg.stage_3)
    error('Stage 2 or Stage 3 directory could not be found.');
end

% Stage 3 functions.
addpath(genpath(cfg.stage_3));

% Stage 2 functions take precedence for shared function names.
addpath(genpath(cfg.stage_2));

%% 2. Verify function resolution

fprintf('Stage 2 launch-angle finder: %s\n', ...
    which('launch_angle_drag'));

fprintf('Stage 2 target error:        %s\n', ...
    which('target_error'));

fprintf('Stage 2 projectile ODE:      %s\n', ...
    which('projectile_ode'));

fprintf('Stage 3 root finder:         %s\n', ...
    which('find_launch_angles_3d'));

fprintf('Stage 3 target error:        %s\n', ...
    which('target_error_3d'));

fprintf('Stage 3 trajectory:          %s\n', ...
    which('trajectory_data_3d'));

fprintf('Stage 3 projectile ODE:      %s\n', ...
    which('projectile_ode_3d'));

required_functions = {
    'launch_angle_drag'
    'target_error'
    'projectile_ode'
    'find_launch_angles_3d'
    'target_error_3d'
    'trajectory_data_3d'
    'projectile_ode_3d'
};

for i = 1:numel(required_functions)

    if isempty(which(required_functions{i}))
        error('Required function not found: %s', ...
            required_functions{i});
    end

end

%% 3. Define validation conditions

target_x = 5;
target_y = 5;

% Stage 3 target coordinates.
cfg.x = target_x;
cfg.y = target_y;
cfg.z = 0;

% Maximum Stage 2 reference integration duration.
tspan = [0, 10];

% No wind is used for these equivalence tests.
cfg.use_wind = false;

% Preserve the original positive drag coefficient for Stage 2.
if cfg.k <= 0
    error('Original drag coefficient must be positive.');
end

launch_time = datetime(2025, 11, 18, 12, 0, 0, ...
    'TimeZone', 'America/Los_Angeles');

%% 4. Define output directory

data_path = fullfile(project_root, 'data');

if ~isfolder(data_path)
    mkdir(data_path);
end

%% 5. Run validation

validation_results = validate_stage_3( ...
    cfg, target_x, target_y, tspan, data_path, launch_time);

%% 6. Report results

fprintf('\n========================================\n');
fprintf('Stage 3 validation completed.\n');
fprintf('========================================\n');

disp(validation_results);

if all(validation_results.passed)
    fprintf('All angle comparisons passed.\n');
else
    warning('Some angle comparisons failed.');
end
