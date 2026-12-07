
function validateScenarioState(scenario,testTimes)
%VALIDATESCENARIOSTATE
% Verify that a scenario's state callback returns valid world positions.
%
% Expected output:
%   N-by-3 matrix of puck center positions.
%
% The number of rows must equal scenario.numPucks.

    validateattributes(testTimes,{'numeric'}, ...
        {'real','finite','vector','nonempty'});

    testTimes = unique(testTimes(:));

    for k = 1:numel(testTimes)

        queryTime = testTimes(k);

        try

            centers = scenario.puckStateFcn(queryTime);

        catch ME

            error('Stage5:InvalidStateCallback', ...
                ['Scenario %s callback failed at t = %.6f s.\n' ...
                 'Underlying error: %s'], ...
                char(string(scenario.name)), ...
                queryTime, ...
                ME.message);

        end

        if ~isnumeric(centers) || ...
                ~isreal(centers) || ...
                ~ismatrix(centers) || ...
                size(centers,2) ~= 3

            error(['Scenario state callback must return a real ' ...
                'N-by-3 numeric matrix.']);

        end

        if size(centers,1) ~= scenario.numPucks

            error(['Scenario state callback returned %d pucks at ' ...
                't = %.6f s; expected %d.'], ...
                size(centers,1), ...
                queryTime, ...
                scenario.numPucks);

        end

        if any(~isfinite(centers(:)))

            error(['Scenario state callback returned non-finite ' ...
                'positions at t = %.6f s.'],queryTime);

        end

    end

end
