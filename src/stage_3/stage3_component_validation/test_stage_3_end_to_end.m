
function message = test_stage_3_end_to_end( ...
    cfg, processed_wind_data, launch_time, results_dir)
%TEST_STAGE_3_END_TO_END Validate the complete wind-enabled Stage 3 model.
%
% Checks:
%   1. Generates initial guesses for the two launch branches.
%   2. Solves the inverse problem with actual processed wind data.
%   3. Filters for successful, physically distinct solutions.
%   4. Independently forward-integrates each accepted solution.
%   5. Checks trajectory completion, finite states, and target accuracy.
%   6. Exports endpoint results and trajectory data.
%
% Inputs:
%   cfg                 - Project configuration
%   processed_wind_data - Processed wind table
%   launch_time         - Datetime corresponding to t = 0
%   results_dir         - Directory for validation outputs
%
% Output:
%   message             - Summary of validation results

    %% 1. Validate inputs

    required_fields = {'v0', 'g', 'k', 'x', 'y', 'z'};

    if ~isstruct(cfg) || ~isscalar(cfg)
        error('cfg must be a scalar configuration structure.');
    end

    for i = 1:numel(required_fields)

        field = required_fields{i};

        if ~isfield(cfg, field) || ...
                ~isnumeric(cfg.(field)) || ...
                ~isscalar(cfg.(field)) || ...
                ~isfinite(cfg.(field))

            error('cfg.%s must be a finite numeric scalar.', field);

        end

    end

    if cfg.v0 <= 0 || cfg.g <= 0 || cfg.k <= 0
        error('v0, g, and k must all be positive for this test.');
    end

    if ~istable(processed_wind_data) || ...
            ~ismember('time', processed_wind_data.Properties.VariableNames) || ...
            ~isdatetime(processed_wind_data.time)

        error('processed_wind_data must be a table with datetime timestamps.');

    end

    if ~isdatetime(launch_time) || ...
            ~isscalar(launch_time) || isnat(launch_time)

        error('launch_time must be a valid scalar datetime.');

    end

    if ~isfolder(results_dir)
        mkdir(results_dir);
    end

    %% 2. Configure the wind-enabled model

    % Explicitly enable wind for this validation.
    cfg_test = cfg;
    cfg_test.use_wind = true;

    weather_start = min(processed_wind_data.time);
    weather_end = max(processed_wind_data.time);

    if launch_time < weather_start || launch_time > weather_end
        error('Launch time falls outside the available weather-data interval.');
    end

    target_position = [cfg_test.x; cfg_test.y; cfg_test.z];

    fprintf('\nWind-enabled end-to-end validation\n');
    fprintf('Target: [%.4f, %.4f, %.4f] m\n', target_position);

    %% 3. Generate initial guesses

    initial_guesses = make_initial_guesses(cfg_test);

    fprintf('\nInitial guesses:\n');
    disp(array2table(initial_guesses, ...
        'VariableNames', {'theta_deg', 'azimuth_deg', 'flight_time_s'}));

    %% 4. Solve the inverse problem

    solver_results_dir = fullfile(results_dir, 'root_finding');

    if ~isfolder(solver_results_dir)
        mkdir(solver_results_dir);
    end

    fprintf('\nRunning wind-enabled launch-angle solver...\n');

    [solutions, ~] = find_launch_angles_3d( ...
        initial_guesses, cfg_test, processed_wind_data, ...
        launch_time, solver_results_dir);

    if ~istable(solutions) || isempty(solutions)
        error('find_launch_angles_3d returned no solution results.');
    end

    required_solution_columns = { ...
        'theta_deg', 'azimuth_deg', 'flight_time', ...
        'error_norm', 'exitflag'};

    if ~all(ismember(required_solution_columns, ...
            solutions.Properties.VariableNames))

        error('The solver output table is missing required columns.');

    end

    %% 5. Identify successful solver results

    solver_tolerance = 1e-3; % m

    finite_solution = ...
        isfinite(solutions.theta_deg) & ...
        isfinite(solutions.azimuth_deg) & ...
        isfinite(solutions.flight_time) & ...
        isfinite(solutions.error_norm);

    solver_success = ...
        solutions.exitflag > 0 & ...
        finite_solution & ...
        solutions.flight_time > 0 & ...
        solutions.error_norm <= solver_tolerance;

    % Also support solver versions that explicitly return an accepted
    % logical column.
    if ismember('accepted', solutions.Properties.VariableNames)
        solver_success = solver_success & logical(solutions.accepted);
    end

    valid_indices = find(solver_success);

    if numel(valid_indices) < 2

        error(['Expected two successful launch solutions, but found %d. ', ...
            'Inspect the root-finding exports in: %s'], ...
            numel(valid_indices), solver_results_dir);

    end

    valid_solutions = solutions(valid_indices, :);

    % Sort by elevation so the low- and high-angle branches are ordered.
    valid_solutions = sortrows(valid_solutions, 'theta_deg');

    %% 6. Verify that the solutions are distinct

    if has_duplicate_solutions(valid_solutions)

        error(['The solver returned two accepted results that represent ', ...
            'the same launch configuration. Distinct branches were expected.']);

    end

    fprintf('\nFound %d distinct successful launch solutions.\n', ...
        height(valid_solutions));

    %% 7. Independently forward-integrate each solution

    n_solutions = height(valid_solutions);

    solution_run = nan(n_solutions, 1);
    theta = valid_solutions.theta_deg;
    azimuth = valid_solutions.azimuth_deg;
    flight_time = valid_solutions.flight_time;

    solver_exitflag = valid_solutions.exitflag;
    solver_residual = valid_solutions.error_norm;

    final_position = nan(n_solutions, 3);
    final_error_components = nan(n_solutions, 3);
    endpoint_error = nan(n_solutions, 1);

    integration_end_time = nan(n_solutions, 1);
    integration_time_error = nan(n_solutions, 1);

    all_states_finite = false(n_solutions, 1);
    event_occurred = false(n_solutions, 1);
    reached_final_time = false(n_solutions, 1);
    passed = false(n_solutions, 1);

    failure_message = strings(n_solutions, 1);

    trajectory_parts = cell(n_solutions, 1);

    if ismember('run', valid_solutions.Properties.VariableNames)
        solution_run = valid_solutions.run;
    else
        solution_run = (1:n_solutions).';
    end

    endpoint_tolerance = 1e-3; % m

    for i = 1:n_solutions

        fprintf('\n----------------------------------------\n');
        fprintf('Forward validation of solution %d\n', i);
        fprintf('----------------------------------------\n');

        try

            %% Check weather-data coverage

            candidate_end_time = launch_time + seconds(flight_time(i));

            if candidate_end_time > weather_end
                error('Solution extends beyond the available weather-data interval.');
            end

            %% Integrate trajectory again

            tspan = [0, flight_time(i)];

            [t, states, te, ~, ~] = trajectory_data_3d( ...
                theta(i), azimuth(i), cfg_test, ...
                processed_wind_data, launch_time, tspan);

            if isempty(t) || isempty(states)
                error('Trajectory integration returned empty results.');
            end

            if size(states, 2) ~= 6
                error('Trajectory state matrix must contain six columns.');
            end

            %% Check all trajectory states

            all_states_finite(i) = all(isfinite(states(:)));

            integration_end_time(i) = t(end);

            integration_time_error(i) = ...
                abs(integration_end_time(i) - flight_time(i));

            time_tolerance = 1e-8 * max(1, flight_time(i));

            event_occurred(i) = ~isempty(te);

            reached_final_time(i) = ...
                ~event_occurred(i) && ...
                integration_time_error(i) <= time_tolerance;

            if ~all_states_finite(i)
                error('Trajectory contains non-finite state values.');
            end

            %% Compare the final position against the target

            final_position(i, :) = states(end, 1:3);

            final_error_components(i, :) = ...
                final_position(i, :) - target_position.';

            endpoint_error(i) = norm(final_error_components(i, :));

            %% Determine whether this trajectory passed

            passed(i) = ...
                solver_exitflag(i) > 0 && ...
                solver_residual(i) <= solver_tolerance && ...
                reached_final_time(i) && ...
                all_states_finite(i) && ...
                endpoint_error(i) <= endpoint_tolerance;

            if ~passed(i)

                if event_occurred(i)
                    failure_message(i) = ...
                        "Trajectory terminated at an event before final time.";

                elseif ~reached_final_time(i)
                    failure_message(i) = ...
                        "Trajectory did not reach the requested final time.";

                elseif endpoint_error(i) > endpoint_tolerance
                    failure_message(i) = ...
                        "Final position lies outside endpoint tolerance.";

                else
                    failure_message(i) = ...
                        "One or more numerical acceptance criteria failed.";

                end

            end

            %% Store trajectory for export

            trajectory_parts{i} = table( ...
                repmat(i, numel(t), 1), ...
                repmat(solution_run(i), numel(t), 1), ...
                t(:), ...
                states(:,1), states(:,2), states(:,3), ...
                states(:,4), states(:,5), states(:,6), ...
                'VariableNames', { ...
                'solution_index', 'solver_run', 'time_s', ...
                'x_m', 'y_m', 'z_m', ...
                'vx_mps', 'vy_mps', 'vz_mps'});

            %% Print result

            fprintf('Elevation:          %.8f degrees\n', theta(i));
            fprintf('Azimuth:            %.8f degrees\n', azimuth(i));
            fprintf('Flight time:        %.8f seconds\n', flight_time(i));
            fprintf('Final position:     [%.8f, %.8f, %.8f] m\n', ...
                final_position(i, :));
            fprintf('Endpoint error:     %.8e m\n', endpoint_error(i));
            fprintf('Reached final time: %d\n', reached_final_time(i));

            if passed(i)
                fprintf('Result: PASS\n');
            else
                fprintf('Result: FAIL - %s\n', failure_message(i));
            end

        catch ME

            failure_message(i) = string(ME.message);
            passed(i) = false;

            fprintf(2, 'Solution %d failed: %s\n', i, ME.message);

        end

    end

    %% 8. Construct endpoint results table

    endpoint_results = table( ...
        solution_run, theta, azimuth, flight_time, ...
        solver_exitflag, solver_residual, ...
        final_position(:,1), ...
        final_position(:,2), ...
        final_position(:,3), ...
        final_error_components(:,1), ...
        final_error_components(:,2), ...
        final_error_components(:,3), ...
        endpoint_error, ...
        integration_end_time, ...
        integration_time_error, ...
        all_states_finite, ...
        event_occurred, ...
        reached_final_time, ...
        passed, ...
        failure_message, ...
        'VariableNames', { ...
        'solver_run', ...
        'theta_deg', 'azimuth_deg', 'flight_time_s', ...
        'solver_exitflag', 'solver_residual_m', ...
        'final_x_m', 'final_y_m', 'final_z_m', ...
        'error_x_m', 'error_y_m', 'error_z_m', ...
        'endpoint_error_m', ...
        'integration_end_time_s', ...
        'integration_time_error_s', ...
        'all_states_finite', ...
        'event_occurred', ...
        'reached_final_time', ...
        'passed', ...
        'failure_message'});

    %% 9. Export endpoint and trajectory data

    endpoint_path = fullfile(results_dir, ...
        'stage_3_end_to_end_results.csv');

    writetable(endpoint_results, endpoint_path);

    nonempty_parts = trajectory_parts(~cellfun(@isempty, trajectory_parts));

    if ~isempty(nonempty_parts)

        trajectory_results = vertcat(nonempty_parts{:});

        trajectory_path = fullfile(results_dir, ...
            'stage_3_end_to_end_trajectories.csv');

        writetable(trajectory_results, trajectory_path);

    end

    fprintf('\n========================================\n');
    fprintf('End-to-end validation summary\n');
    fprintf('========================================\n');

    disp(endpoint_results);

    fprintf('Passed trajectories: %d of %d\n', ...
        sum(passed), n_solutions);

    fprintf('Endpoint results: %s\n', endpoint_path);

    %% 10. Determine final test status

    if ~all(passed)

        failed_indices = find(~passed);

        error(['End-to-end validation failed for %d of %d trajectories. ', ...
            'Inspect the endpoint results in: %s'], ...
            numel(failed_indices), n_solutions, results_dir);

    end

    maximum_endpoint_error = max(endpoint_error);

    message = sprintf([ ...
        '%d distinct wind-enabled solutions successfully forward-integrated; ', ...
        'all reached the target within %.3e m; ', ...
        'maximum endpoint error %.3e m.'], ...
        n_solutions, endpoint_tolerance, maximum_endpoint_error);

end


%% Local helper functions

function initial_guesses = make_initial_guesses(cfg)
% Generate low- and high-angle initial guesses from vacuum ballistics.
%
% These are starting guesses only. Wind and drag are handled by the
% actual nonlinear solver.

    horizontal_distance = hypot(cfg.x, cfg.z);

    if horizontal_distance <= eps
        error(['The current initial-guess construction requires a ', ...
            'nonzero horizontal target distance.']);
    end

    azimuth_guess = atan2d(cfg.z, cfg.x);

    discriminant = cfg.v0^4 - ...
        cfg.g * (cfg.g * horizontal_distance^2 + ...
        2 * cfg.y * cfg.v0^2);

    if discriminant >= 0

        theta_low = atand( ...
            (cfg.v0^2 - sqrt(discriminant)) / ...
            (cfg.g * horizontal_distance));

        theta_high = atand( ...
            (cfg.v0^2 + sqrt(discriminant)) / ...
            (cfg.g * horizontal_distance));

        theta_guesses = [theta_low; theta_high];

    else

        % Vacuum ballistics cannot reach the target. These are fallback
        % guesses for the wind-enabled nonlinear solver.
        warning(['Vacuum ballistic solutions do not exist for this target. ', ...
            'Using approximate 45 and 75 degree initial guesses.']);

        theta_guesses = [45; 75];

    end

    initial_flight_times = horizontal_distance ./ ...
        (cfg.v0 .* cosd(theta_guesses));

    if any(~isfinite(initial_flight_times)) || ...
            any(initial_flight_times <= 0)

        error('Could not construct valid initial flight-time guesses.');

    end

    initial_guesses = [ ...
        theta_guesses, ...
        repmat(azimuth_guess, 2, 1), ...
        initial_flight_times];

end


function duplicate = has_duplicate_solutions(solutions)
% Determine whether two solutions represent the same launch configuration.

    duplicate = false;

    if height(solutions) < 2
        return;
    end

    direction_tolerance = 1e-4;
    time_tolerance = 1e-3;

    for i = 1:height(solutions)-1

        direction_i = launch_direction( ...
            solutions.theta_deg(i), solutions.azimuth_deg(i));

        for j = i+1:height(solutions)

            direction_j = launch_direction( ...
                solutions.theta_deg(j), solutions.azimuth_deg(j));

            same_direction = ...
                norm(direction_i - direction_j) <= direction_tolerance;

            same_time = abs( ...
                solutions.flight_time(i) - ...
                solutions.flight_time(j)) <= time_tolerance;

            if same_direction && same_time
                duplicate = true;
                return;
            end

        end

    end

end


function direction = launch_direction(theta_deg, azimuth_deg)
% Convert elevation and azimuth into a unit launch-direction vector.

    direction = [ ...
        cosd(theta_deg) * cosd(azimuth_deg); ...
        sind(theta_deg); ...
        cosd(theta_deg) * sind(azimuth_deg)];

    direction = direction / norm(direction);

end
