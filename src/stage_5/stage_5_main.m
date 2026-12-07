
function stage5Results = stage_5_main()
% STAGE_5_MAIN
%
% Scenario-adaptive Stage 5 entry point.
%
% Each scenario adapter must provide a common interface containing:
%   surface geometry
%   launcher position
%   projectile properties
%   puck state callback
%   obstacle geometry
%   firing-time interval
%   projectile integration interval
%
% Scenario A is implemented here.
% Scenarios B and C will be added through the same dispatcher.

clc;
close all;

%% 1. Project setup

stage5_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(stage5_dir);
project_root = fileparts(src_dir);

addpath(genpath(src_dir));
addpath(stage5_dir);

cfg = config_project();

if ~isfield(cfg,'stage5') || ~isfield(cfg.stage5,'scenario')
    error('cfg.stage5.scenario must be defined in config_project.m.');
end

stage_3_dir = cfg.stage_3;

if ~isfolder(stage_3_dir)
    error('Stage 3 directory not found: %s',stage_3_dir);
end

addpath(genpath(stage_3_dir));

scenarioName = upper(string(cfg.stage5.scenario));

fprintf('\n====================================\n');
fprintf('STAGE 5 INITIALIZATION\n');
fprintf('====================================\n');

fprintf('Selected scenario: %s\n',scenarioName);


%% 2. Load and process weather data

wind_csv_path = fullfile(project_root,'data','wind_data.csv');

if ~isfile(wind_csv_path)
    error('Wind CSV file not found: %s',wind_csv_path);
end

t_interval = ["18T00","19T23"];

wind_data = load_api(wind_csv_path,t_interval);

if height(wind_data) ~= 48
    warning('Expected 48 hourly observations, received %d.', ...
        height(wind_data));
end

processed_wind_data = process_wind_data(wind_data);
processed_wind_data = sortrows(processed_wind_data,'time');

fprintf('\nLoaded %d hourly wind observations.\n', ...
    height(processed_wind_data));

% Time zero of the puck simulation corresponds to this timestamp.
wind_time_origin = datetime(2025,11,18,12,0,0, ...
    'TimeZone','America/Los_Angeles');


%% 3. Prepare selected scenario

switch scenarioName

    case "A"

        fprintf('\nPreparing Scenario A...\n');

        scenario = prepareScenarioA(cfg);

    case "B"

        fprintf('\nPreparing Scenario B...\n');

        scenario = prepareScenarioB(cfg);

    case "C"

        error(['Scenario C has not yet been connected. ' ...
            'Implement prepareScenarioC.m first.']);

    otherwise

        error('Unknown Stage 5 scenario: %s',scenarioName);

end


%% 4. Validate common scenario interface

validateScenarioInterface(scenario);

fprintf('\nScenario initialized successfully.\n');

fprintf('Scenario: %s\n',scenario.name);
fprintf('Pucks: %d\n',scenario.numPucks);

fprintf('Arena radius: %.3f m\n', ...
    scenario.arenaRadius);

fprintf('Puck radius: %.3f m\n', ...
    scenario.puckRadius);

fprintf('Projectile radius: %.4f m\n', ...
    scenario.projectileRadius);

fprintf('Firing-time interval: %.3f to %.3f s\n', ...
    scenario.fireTimeRange);

fprintf('Projectile integration interval: %.3f to %.3f s\n', ...
    scenario.projectileTspan);


%% 5. Validate scenario state callback

%% 5. Validate scenario state callback

flightDuration = ...
    scenario.projectileTspan(end) - ...
    scenario.projectileTspan(1);

testTimes = unique([ ...
    0, ...
    mean(scenario.fireTimeRange), ...
    scenario.fireTimeRange(2) + flightDuration]);

validateScenarioState(scenario,testTimes);

fprintf('\nScenario state callback verified.\n');


%% 3. Prepare selected scenario

switch scenarioName

    case "A"

        fprintf('\nPreparing Scenario A...\n');

        scenario = prepareScenarioA(cfg);

    case "B"

        fprintf('\nPreparing Scenario B...\n');

        scenario = prepareScenarioB(cfg);

    case "C"

        fprintf('\nPreparing Scenario C...\n');

        scenario = prepareScenarioC(cfg);

    otherwise

        error('Unknown Stage 5 scenario: %s',scenarioName);

end

%% 7. Store shared execution information

stage5Results.scenarioName = scenarioName;
stage5Results.scenario = scenario;
stage5Results.processedWindData = processed_wind_data;
stage5Results.windTimeOrigin = wind_time_origin;

fprintf('\n====================================\n');
fprintf('STAGE 5 EXECUTION COMPLETE\n');
fprintf('====================================\n');

fprintf('Scenario: %s\n',scenarioName);

end



