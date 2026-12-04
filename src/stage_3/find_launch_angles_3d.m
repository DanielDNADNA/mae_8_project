
function [solutions, history] = find_launch_angles_3d( ...
    initial_guesses, cfg, processed_wind_data, launch_time, data_dir)
%FIND_LAUNCH_ANGLES_3D Find distinct launch configurations that hit a target.
%
% Inputs:
%   initial_guesses     - N-by-3 matrix:
%                         [theta_deg, azimuth_deg, flight_time]
%   cfg                 - Configuration structure, including target x/y/z
%   processed_wind_data - Processed wind data
%   launch_time         - Datetime corresponding to t = 0
%   data_dir            - Directory in which to export results
%
% Outputs:
%   solutions - Results for every root-finding attempt
%   history   - Iteration-by-iteration convergence history
%
% The function searches for two distinct valid solutions.
% If fewer than two are found, it returns all attempts and any
% accepted solutions. The calling function determines whether this
% constitutes a validation failure.
%
% Requires MATLAB Optimization Toolbox (fsolve).

    %% 1. Validate inputs

    if ~isnumeric(initial_guesses) || ...
            isempty(initial_guesses) || size(initial_guesses, 2) ~= 3

        error(['initial_guesses must be a nonempty N-by-3 matrix: ', ...
               '[theta_deg, azimuth_deg, flight_time].']);

    end

    if any(~isfinite(initial_guesses), 'all') || ...
            any(initial_guesses(:,3) <= 0)

        error('Initial guesses must be finite and flight times positive.');

    end

    if ~isfolder(data_dir)
        mkdir(data_dir);
    end

    %% 2. Search settings

    target_solution_count = 2;

    % Maximum number of root-finding attempts.
    max_attempts = max(12, 3 * size(initial_guesses, 1));

    % Maximum acceptable position residual.
    solution_tolerance = 1e-3;

    % Criteria for identifying duplicate solutions.
    direction_tolerance = 1e-4;
    time_tolerance = 1e-3;

    % Perturbations applied to initial guesses when retries are needed.
    theta_offsets = [-5, 5, -10, 10, -15, 15, -20, 20, -25, 25];

    azimuth_offsets = [5, -5, 10, -10, 15, -15, 20, -20, 25, -25];

    time_factors = [0.9, 1.1, 0.8, 1.2, 0.7, 1.3, ...
                    0.6, 1.4, 0.5, 1.5];

    %% 3. Configure solver

    options = optimoptions('fsolve', ...
        'Display', 'iter', ...
        'Algorithm', 'trust-region-dogleg', ...
        'FunctionTolerance', 1e-10, ...
        'StepTolerance', 1e-10, ...
        'OptimalityTolerance', 1e-10, ...
        'MaxIterations', 500, ...
        'MaxFunctionEvaluations', 3000, ...
        'OutputFcn', @record_iteration);

    %% 4. Initialize history and storage

    history = table('Size', [0 9], ...
        'VariableTypes', repmat({'double'}, 1, 9), ...
        'VariableNames', {'run', 'iteration', ...
        'theta_deg', 'azimuth_deg', 'flight_time', ...
        'error_x', 'error_y', 'error_z', 'error_norm'});

    % Solution columns:
    % run, initial theta, initial azimuth, initial flight time,
    % final theta, final azimuth, final flight time,
    % dx, dy, dz, error norm, exit flag, iterations.

    solution_data = nan(max_attempts, 13);

    accepted_data = false(max_attempts, 1);

    failure_messages = strings(max_attempts, 1);

    n_initial_guesses = size(initial_guesses, 1);

    n_solutions_found = 0;
    attempt = 0;

    current_run = 0;

    %% 5. Search for distinct valid solutions

    while n_solutions_found < target_solution_count && ...
            attempt < max_attempts

        attempt = attempt + 1;
        current_run = attempt;

        fprintf('\n========================================\n');
        fprintf('Root-finding attempt %d of %d\n', attempt, max_attempts);
        fprintf('========================================\n');

        %% Generate initial guess

        seed_index = mod(attempt - 1, n_initial_guesses) + 1;

        candidate_guess = initial_guesses(seed_index, :);

        % Determine whether this is a retry of an existing seed.
        retry_index = floor((attempt - 1) / n_initial_guesses);

        if retry_index > 0

            pattern_index = mod(retry_index - 1, ...
                numel(theta_offsets)) + 1;

            candidate_guess(1) = candidate_guess(1) + ...
                theta_offsets(pattern_index);

            candidate_guess(2) = candidate_guess(2) + ...
                azimuth_offsets(pattern_index);

            candidate_guess(3) = candidate_guess(3) * ...
                time_factors(pattern_index);

        end

        fprintf('Initial elevation:   %.6f degrees\n', candidate_guess(1));
        fprintf('Initial azimuth:     %.6f degrees\n', candidate_guess(2));
        fprintf('Initial flight time: %.6f seconds\n', candidate_guess(3));

        initial_parameters = [ ...
            candidate_guess(1); ...
            candidate_guess(2); ...
            log(candidate_guess(3))];

        %% Run root finder

        try

            % Record the initial residual.
            initial_error = evaluate_error(initial_parameters);

            append_history(0, initial_parameters, initial_error);

            % Solve the nonlinear system.
            [root, ~, exitflag, output] = fsolve( ...
                @evaluate_error, initial_parameters, options);

            %% Extract final solution

            theta = root(1);

            % Normalize azimuth to [-180, 180).
            azimuth = mod(root(2) + 180, 360) - 180;

            flight_time = exp(root(3));

            final_error = evaluate_error(root);

            error_norm = norm(final_error);

            solution_data(attempt, :) = [ ...
                attempt, candidate_guess, ...
                theta, azimuth, flight_time, ...
                final_error(1), final_error(2), final_error(3), ...
                error_norm, exitflag, output.iterations];

            %% Check solver convergence

            if exitflag <= 0

                failure_messages(attempt) = ...
                    sprintf('fsolve did not converge (exitflag = %d).', ...
                    exitflag);

                fprintf('Attempt %d rejected: %s\n', ...
                    attempt, failure_messages(attempt));

                continue;

            end

            if error_norm > solution_tolerance

                failure_messages(attempt) = ...
                    sprintf('Residual norm %.4e exceeds tolerance %.4e.', ...
                    error_norm, solution_tolerance);

                fprintf('Attempt %d rejected: %s\n', ...
                    attempt, failure_messages(attempt));

                continue;

            end

            %% Check for duplicate solutions

            candidate_direction = launch_direction(theta, azimuth);

            is_duplicate = false;
            duplicate_of = nan;

            previous_solutions = find(accepted_data(1:attempt-1));

            for j = previous_solutions.'

                previous_direction = launch_direction( ...
                    solution_data(j, 5), solution_data(j, 6));

                previous_time = solution_data(j, 7);

                same_direction = ...
                    norm(candidate_direction - previous_direction) ...
                    <= direction_tolerance;

                same_flight_time = ...
                    abs(flight_time - previous_time) <= time_tolerance;

                if same_direction && same_flight_time

                    is_duplicate = true;
                    duplicate_of = j;
                    break;

                end

            end

            if is_duplicate

                failure_messages(attempt) = ...
                    sprintf('Duplicate of accepted solution from attempt %d.', ...
                    duplicate_of);

                fprintf('Attempt %d rejected: %s\n', ...
                    attempt, failure_messages(attempt));

                continue;

            end

            %% Accept new solution

            accepted_data(attempt) = true;

            n_solutions_found = n_solutions_found + 1;

            fprintf('\nAccepted solution %d of %d:\n', ...
                n_solutions_found, target_solution_count);

            fprintf('  Elevation:   %.8f degrees\n', theta);
            fprintf('  Azimuth:     %.8f degrees\n', azimuth);
            fprintf('  Flight time: %.8f seconds\n', flight_time);
            fprintf('  Error norm:  %.8e m\n', error_norm);

        catch ME

            %% Handle failed attempt

            % Preserve the failed attempt in the solution table.
            solution_data(attempt, :) = [ ...
                attempt, candidate_guess, ...
                nan(1, 7), -99, nan];

            failure_messages(attempt) = string(ME.message);

            fprintf(2, 'Attempt %d rejected: %s\n', ...
                attempt, ME.message);

            % Continue to the next initial guess.
            continue;

        end

    end

    %% 6. Construct solution table

    solution_data = solution_data(1:attempt, :);

    solutions = array2table(solution_data, ...
        'VariableNames', {'run', ...
        'initial_theta_deg', 'initial_azimuth_deg', ...
        'initial_flight_time', ...
        'theta_deg', 'azimuth_deg', 'flight_time', ...
        'error_x', 'error_y', 'error_z', ...
        'error_norm', 'exitflag', 'iterations'});

    solutions.accepted = accepted_data(1:attempt);

    solutions.failure_message = failure_messages(1:attempt);

    history_path = fullfile(data_dir, ...
        'stage_3_root_finding_history.csv');

    solutions_path = fullfile(data_dir, ...
        'stage_3_root_finding_solutions.csv');

    writetable(history, history_path);
    writetable(solutions, solutions_path);

    %% 7. Plot convergence

    figure('Name', 'Stage 3 Root-Finding Convergence');

    tiledlayout(2, 1);

    % Position-error norm.
    nexttile;
    hold on;

    for run = 1:attempt

        run_data = history(history.run == run, :);

        if isempty(run_data)
            continue;
        end

        semilogy(run_data.iteration, ...
            run_data.error_norm, '.-', ...
            'DisplayName', sprintf('Attempt %d', run));

    end

    xlabel('Iteration');
    ylabel('Position error norm (m)');
    title('Root-Finding Convergence');
    grid on;

    if ~isempty(history)
        legend('Location', 'best');
    end

    % Individual residual components.
    nexttile;
    hold on;

    for run = 1:attempt

        run_data = history(history.run == run, :);

        if isempty(run_data)
            continue;
        end

        plot(run_data.iteration, run_data.error_x, '.-', ...
            'DisplayName', sprintf('Attempt %d: x', run));

        plot(run_data.iteration, run_data.error_y, '--', ...
            'DisplayName', sprintf('Attempt %d: y', run));

        plot(run_data.iteration, run_data.error_z, ':', ...
            'DisplayName', sprintf('Attempt %d: z', run));

    end

    xlabel('Iteration');
    ylabel('Position error (m)');
    title('Individual Position-Error Components');
    grid on;

    if ~isempty(history)
        legend('Location', 'best');
    end

    convergence_path = fullfile(data_dir, ...
        'stage_3_root_finding_convergence.png');

    exportgraphics(gcf, convergence_path, 'Resolution', 300);

    %% 8. Report search results

    fprintf('\n========================================\n');
    fprintf('Root-finding summary\n');
    fprintf('========================================\n');

    fprintf('Attempts: %d\n', attempt);

    fprintf('Distinct valid solutions: %d of %d\n', ...
        n_solutions_found, target_solution_count);

    fprintf('\nExported results to:\n%s\n', data_dir);

    %% 9. Report insufficient solutions without terminating

    if n_solutions_found < target_solution_count

        warning('find_launch_angles_3d:InsufficientSolutions', ...
            ['Search completed after %d attempts. ', ...
             'Found %d of %d requested distinct solutions. ', ...
             'Returning all attempts and any accepted solutions. ', ...
             'Inspect the exported results in: %s'], ...
            attempt, n_solutions_found, ...
            target_solution_count, data_dir);

    end

    %% Nested functions

    function position_error = evaluate_error(parameters)

        theta = parameters(1);
        azimuth = parameters(2);
        flight_time = exp(parameters(3));

        if ~isfinite(flight_time) || flight_time <= 0
            error('Candidate flight time is invalid.');
        end

        % Check weather-data coverage for wind-enabled simulations.
        if cfg.use_wind

            weather_start = min(processed_wind_data.time);
            weather_end = max(processed_wind_data.time);

            candidate_end_time = launch_time + seconds(flight_time);

            if launch_time < weather_start || ...
                    candidate_end_time > weather_end

                error(['Candidate flight time extends outside ', ...
                    'the available weather-data interval.']);

            end

        end

        [position_error, ~, ~, ~, is_valid] = target_error_3d( ...
            theta, azimuth, flight_time, ...
            cfg, processed_wind_data, launch_time);

        if ~is_valid || any(~isfinite(position_error))
            error('Invalid trajectory encountered during root finding.');
        end

    end

    function append_history(iteration, parameters, position_error)

        theta = parameters(1);
        azimuth = parameters(2);
        flight_time = exp(parameters(3));

        error_norm = norm(position_error);

        new_row = {current_run, iteration, ...
            theta, azimuth, flight_time, ...
            position_error(1), position_error(2), ...
            position_error(3), error_norm};

        history(end+1, :) = new_row;

    end

    function stop = record_iteration(parameters, optim_values, state)

        stop = false;

        if strcmp(state, 'iter')

            position_error = evaluate_error(parameters);

            append_history(optim_values.iteration, ...
                parameters, position_error);

        end

    end

    function direction = launch_direction(theta, azimuth)

        direction = [
            cosd(theta) * cosd(azimuth);
            sind(theta);
            cosd(theta) * sind(azimuth)
        ];

        direction = direction / norm(direction);

    end

end
