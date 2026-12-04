
function validation_results = validate_stage_3_components()
%VALIDATE_STAGE_3_COMPONENTS Run Stage 3 validation tests.
%
% This is the only function the user needs to call. It:
%   1. Sets up project paths.
%   2. Loads the project configuration.
%   3. Loads and processes wind data.
%   4. Defines the launch time.
%   5. Runs three component tests and one end-to-end test.
%   6. Prints and exports a summary of the results.
%
% Run from MATLAB with:
%   validate_stage_3_components

    %% 1. Project setup

    validation_dir = fileparts(mfilename('fullpath'));
    stage3_dir = fileparts(validation_dir);
    src_dir = fileparts(stage3_dir);
    project_root = fileparts(src_dir);

    addpath(genpath(src_dir));

    fprintf('\n========================================\n');
    fprintf('Stage 3 validation\n');
    fprintf('========================================\n');
    fprintf('Project root: %s\n', project_root);

    %% 2. Load project configuration

    cfg = config_project();

    if ~isfield(cfg, 'g') || ~isscalar(cfg.g) || ...
            ~isfinite(cfg.g) || cfg.g <= 0

        error('config_project must provide a positive finite cfg.g.');

    end

    %% 3. Load and process wind data

    wind_data_path = fullfile(project_root, 'data', 'wind_data.csv');
    wind_interval = ["18T00", "19T23"];

    if ~isfile(wind_data_path)
        error('Wind data file not found: %s', wind_data_path);
    end

    fprintf('\nLoading wind data...\n');

    raw_wind_data = load_api(wind_data_path, wind_interval);

    if ~istable(raw_wind_data) || ...
            ~ismember('time', raw_wind_data.Properties.VariableNames)

        error('load_api must return a table containing a time variable.');

    end

    % Ensure observations are chronological.
    raw_wind_data = sortrows(raw_wind_data, 'time');

    fprintf('Loaded %d wind observations.\n', height(raw_wind_data));

    % Convert wind measurements to Cartesian components.
    processed_wind_data = process_wind_data(raw_wind_data);

    % The Stage 3 interpolation function expects a table.
    if ~istable(processed_wind_data)

        error('process_wind_data must return a table. Received: %s', ...
            class(processed_wind_data));

    end

    % Preserve timestamps if process_wind_data did not include them.
    if ~ismember('time', processed_wind_data.Properties.VariableNames)

        if height(processed_wind_data) ~= height(raw_wind_data)

            error(['Processed wind data does not contain timestamps ', ...
                'and its height does not match the raw data.']);

        end

        processed_wind_data.time = raw_wind_data.time;

    end

    % Validate timestamp format and row alignment.
    if ~isdatetime(processed_wind_data.time)

        error('Processed wind timestamps must be datetime values.');

    end

    if height(processed_wind_data) ~= height(raw_wind_data)

        error('Processed and raw wind data have different numbers of rows.');

    end

    processed_wind_data = sortrows(processed_wind_data, 'time');

    fprintf('Processed wind data successfully.\n');

    %% 4. Define launch time

    % Match the launch time used by trajectory_3_main.
    launch_time = datetime(2025, 11, 18, 12, 0, 0, ...
        'TimeZone', 'America/Los_Angeles');

    if launch_time < min(processed_wind_data.time) || ...
            launch_time > max(processed_wind_data.time)

        error('Launch time falls outside the loaded wind-data interval.');

    end

    fprintf('Launch time: %s\n', string(launch_time));

    %% 5. Define validation tests

    test_names = [
        "Wind component conversion"
        "Wind interpolation"
        "Wind-dependent equations of motion"
        "Wind-enabled end-to-end target solution"
    ];

    % Separate output directory for the end-to-end test.
    end_to_end_results_dir = fullfile( ...
        project_root, 'data', 'validation_stage_3_end_to_end');

    % Check whether MATLAB can locate the end-to-end test.
    end_to_end_test_path = which('test_stage_3_end_to_end');

    if isempty(end_to_end_test_path)

        warning(['MATLAB cannot locate test_stage_3_end_to_end.m. ', ...
            'The fourth test will fail until that file is saved ', ...
            'somewhere under src.']);

    else

        fprintf('End-to-end test found: %s\n', end_to_end_test_path);

    end

    % Each function handle runs one independent validation test.
    test_functions = {
        @() test_wind_conversion(raw_wind_data, processed_wind_data)
        @() test_wind_interpolation(processed_wind_data)
        @() test_wind_dynamics(cfg, launch_time)
        @() test_stage_3_end_to_end( ...
            cfg, processed_wind_data, launch_time, ...
            end_to_end_results_dir)
    };

    passed = false(numel(test_names), 1);
    details = strings(numel(test_names), 1);

    %% 6. Run tests independently

    for test_index = 1:numel(test_names)

        fprintf('\n----------------------------------------\n');
        fprintf('Test %d: %s\n', test_index, test_names(test_index));
        fprintf('----------------------------------------\n');

        try

            details(test_index) = string( ...
                test_functions{test_index}());

            passed(test_index) = true;

            fprintf('PASS: %s\n', details(test_index));

        catch ME

            details(test_index) = string(getReport( ...
                ME, 'basic', 'hyperlinks', 'off'));

            passed(test_index) = false;

            fprintf(2, 'FAIL: %s\n', ME.message);

        end

    end

    %% 7. Summarize and export results

    validation_results = table( ...
        test_names, passed, details, ...
        'VariableNames', {'test', 'passed', 'details'});

    fprintf('\n========================================\n');
    fprintf('Stage 3 validation summary\n');
    fprintf('========================================\n');

    disp(validation_results);

    fprintf('Passed: %d of %d tests\n', ...
        sum(passed), numel(passed));

    results_path = fullfile(project_root, 'data', ...
        'stage_3_validation_summary.csv');

    writetable(validation_results, results_path);

    fprintf('Results exported to: %s\n', results_path);

    %% 8. Final status

    if all(passed)

        fprintf('\nAll Stage 3 validation tests passed.\n');

    else

        warning('One or more Stage 3 validation tests failed.');

    end

end
