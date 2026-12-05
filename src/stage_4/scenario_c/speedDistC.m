function SD = speedDistC(S, s2, tEq)
    % Speed distribution of the pucks over time and in equilibrium,
    % compared with the 2D Maxwell-Boltzmann distribution.
    %
    % Inputs:
    %   S   - simulation from simulateScenarioC
    %   s2  - sigma^2 used for the Maxwell-Boltzmann curve [m^2/s^2]
    %         (use sig.kin from sigma2C to test the SHAPE)
    %   tEq - equilibrium statistics use t >= tEq [s]
    %
    % Settings from S.cfg (config_project): C_tShow, C_window,
    % C_snapTimes, C_speedRange, C_speedBins, C_speedMapBins, C_plotGrid,
    % C_ksNoise.
    %
    % Output SD:
    %   SD.edges, SD.centers - speed bins for histograms [m/s]
    %   SD.vv, SD.fMB        - Maxwell-Boltzmann pdf on a fine grid
    %   SD.meanSpeedMB       - MB mean speed sqrt(pi*s2/2) [m/s]
    %   SD.tC, SD.vC, SD.M   - speed pdf map vs time (columns = windows)
    %   SD.ks                - KS distance to MB for each window
    %   SD.noise             - KS level for independent samples
    %   SD.snap              - struct array: .t, .label, .v, .ks
    %   SD.vLate, SD.ksLate  - equilibrium speeds and their KS distance

    cfg = S.cfg;

    tShow = min(cfg.C_tShow, S.t(end));
    window = cfg.C_window;
    snapTimes = cfg.C_snapTimes(cfg.C_snapTimes < S.t(end));

    %% Maxwell-Boltzmann reference

    SD.s2 = s2;
    SD.edges = linspace(0, cfg.C_speedRange * sqrt(s2), cfg.C_speedBins + 1);
    SD.centers = (SD.edges(1:end - 1) + SD.edges(2:end)) / 2;
    SD.vv = linspace(0, SD.edges(end), cfg.C_plotGrid);
    SD.fMB = SD.vv / s2 .* exp(-SD.vv.^2 / (2 * s2));
    SD.meanSpeedMB = sqrt(pi / 2 * s2);

    %% Speed pdf vs time

    tE = 0:window:tShow;
    nT = numel(tE) - 1;
    SD.tC = tE(1:end - 1) + window / 2;

    vE = linspace(0, SD.edges(end), cfg.C_speedMapBins + 1);
    SD.vC = (vE(1:end - 1) + vE(2:end)) / 2;

    SD.M = zeros(numel(SD.vC), nT);
    SD.ks = zeros(nT, 1);

    for b = 1:nT
        rows = S.t >= tE(b) & S.t < tE(b + 1);
        v = reshape(S.Sp(rows, :), [], 1);
        SD.M(:, b) = histcounts(v, vE, 'Normalization', 'pdf')';
        SD.ks(b) = ksMaxwellC(v, s2);
    end

    samplesPerWindow = round(window / (S.t(2) - S.t(1))) * size(S.Sp, 2);
    SD.noise = cfg.C_ksNoise / sqrt(max(samplesPerWindow, 1));

    %% Snapshot histograms

    SD.snap = struct('t', {}, 'label', {}, 'v', {}, 'ks', {});

    for k = 1:numel(snapTimes)
        rows = S.t >= snapTimes(k) & S.t < snapTimes(k) + window;
        v = reshape(S.Sp(rows, :), [], 1);
        SD.snap(k).t = snapTimes(k);
        SD.snap(k).label = sprintf('t = %.1f s', snapTimes(k));
        SD.snap(k).v = v;
        SD.snap(k).ks = ksMaxwellC(v, s2);
    end

    %% Equilibrium

    late = S.t >= tEq;
    SD.vLate = reshape(S.Sp(late, :), [], 1);
    SD.ksLate = ksMaxwellC(SD.vLate, s2);

    k = numel(SD.snap) + 1;
    SD.snap(k).t = tEq;
    SD.snap(k).label = sprintf('t \\geq %g s (equilibrium)', tEq);
    SD.snap(k).v = SD.vLate;
    SD.snap(k).ks = SD.ksLate;

end
