%% Verification Metrics

initialSpeed = speedHistory(1);
finalSpeed = speedHistory(end);

maxSpeed = max(speedHistory);
minSpeed = min(speedHistory);
meanSpeed = mean(speedHistory);
stdSpeed = std(speedHistory);

speedVariation = maxSpeed - minSpeed;

% Assume unit mass (m = 1 kg)
KE = 0.5*speedHistory.^2;

initialKE = KE(1);
maxEnergyDrift = max(abs((KE-initialKE)/initialKE));

speedRatio = finalSpeed/initialSpeed;

%% Display Verification Results

fprintf('\n========================================\n');
fprintf('SIMULATION VERIFICATION RESULTS\n');
fprintf('========================================\n');

fprintf('Initial Speed               = %.12f m/s\n',initialSpeed);
fprintf('Final Speed                 = %.12f m/s\n',finalSpeed);

fprintf('\n');

fprintf('Maximum Speed               = %.12f m/s\n',maxSpeed);
fprintf('Minimum Speed               = %.12f m/s\n',minSpeed);
fprintf('Mean Speed                  = %.12f m/s\n',meanSpeed);
fprintf('Speed Standard Deviation    = %.3e m/s\n',stdSpeed);

fprintf('\n');

fprintf('Speed Variation             = %.3e m/s\n',speedVariation);
fprintf('Final/Initial Speed Ratio   = %.12f\n',speedRatio);

fprintf('\n');

fprintf('Initial Kinetic Energy      = %.12f J\n',initialKE);
fprintf('Maximum Energy Drift        = %.3e\n',maxEnergyDrift);

fprintf('\n');

fprintf('Total Simulation Time       = %.2f s\n',T);
fprintf('Time Step                   = %.4f s\n',dt);
fprintf('Number of Steps             = %d\n',N);

fprintf('========================================\n');
