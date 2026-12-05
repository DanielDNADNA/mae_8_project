function ST = steadyTimeC(S)
    % Estimates when the puck gas has reached steady state (equilibrium).
    % Stage 5 should fire only after this time.
    %
    % The run is cut into windows of C_steadyWindow seconds. For each:
    %   KE(t) = <v^2>/2 of all pucks in the window   (temperature)
    %   KS(t) = KS distance between the window's speeds and the
    %           Maxwell-Boltzmann distribution at the window's own
    %           temperature (tests the SHAPE only)
    % Reference levels are the averages over the last C_steadyRefFrac of
    % the run. Steady state is the first time at which both the smoothed
    % KS (moving average over C_steadySmooth windows) is below
    % C_steadyKsFactor times its reference level and the smoothed KE is
    % within C_steadyKeTol of its reference.
    %
    % Input:
    %   S - simulation from simulateScenarioC (settings from S.cfg)
    %
    % Output ST:
    %   ST.tSteady - estimated steady-state time [s] (NaN if not reached)
    %   ST.tC      - window centre times [s]
    %   ST.ke, ST.ks           - per-window values
    %   ST.keRef, ST.ksRef     - reference (late-time) levels
    %   ST.keSmooth, ST.ksSmooth - smoothed values

    cfg = S.cfg;
    window = cfg.C_steadyWindow;

    tE = 0:window:S.t(end);
    nW = numel(tE) - 1;

    if nW < cfg.C_steadySmooth
        error('Run too short (%g s) to detect steady state.', S.t(end));
    end

    ST.tC = (tE(1:end - 1) + window / 2)';
    ST.ke = zeros(nW, 1);
    ST.ks = zeros(nW, 1);

    for b = 1:nW
        rows = S.t >= tE(b) & S.t < tE(b + 1);
        v2 = S.VX(rows, :).^2 + S.VY(rows, :).^2;
        ST.ke(b) = mean(v2(:)) / 2;
        ST.ks(b) = ksMaxwellC(sqrt(v2(:)), ST.ke(b));
    end

    lateWindows = ST.tC >= (1 - cfg.C_steadyRefFrac) * S.t(end);
    ST.keRef = mean(ST.ke(lateWindows));
    ST.ksRef = mean(ST.ks(lateWindows));

    ST.keSmooth = movmean(ST.ke, cfg.C_steadySmooth);
    ST.ksSmooth = movmean(ST.ks, cfg.C_steadySmooth);

    ok = ST.ksSmooth <= cfg.C_steadyKsFactor * ST.ksRef & ...
        abs(ST.keSmooth - ST.keRef) <= cfg.C_steadyKeTol * ST.keRef;

    first = find(ok, 1);

    if isempty(first)
        ST.tSteady = NaN;
    else
        ST.tSteady = tE(first);
    end

end
