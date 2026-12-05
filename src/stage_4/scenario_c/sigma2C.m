function sig = sigma2C(S, tEq)
    % Estimates sigma^2 = kT/m (the "temperature") of the puck gas in two
    % independent ways. Settings come from S.cfg (config_project).
    %
    % Inputs:
    %   S   - simulation from simulateScenarioC
    %   tEq - only records with t >= tEq are used [s] (normally cfg.C_tEq)
    %
    % Output sig:
    %   sig.kin   - from kinetic energy: in 2D <v^2> = 2 sigma^2,
    %               so sigma^2 = <v^2>/2 over t >= tEq
    %   sig.th    - point-puck theory from energy conservation:
    %               sigma^2 + g*<y>(sigma^2) = E0/N   (2D equipartition
    %               plus the Boltzmann height distribution)
    %   sig.ratio - sig.kin / sig.th (1 for point pucks; < 1 when the
    %               finite puck size pushes pucks uphill)
    %   sig.Eper  - initial energy per puck per unit mass [m^2/s^2]
    %   sig.vLate - speeds used (t >= tEq) [m/s]
    %
    % A third estimate, from the slope of the density vs height, is
    % returned by densityC (D.sig2slope).

    cfg = S.cfg;
    N = cfg.C_numPucks;
    Re = cfg.C_arenaR - cfg.C_puckR;
    g = cfg.g * sind(cfg.C_tiltDeg);
    late = S.t >= tEq;

    if ~any(late)
        error('tEq = %g s is after the end of the run (%g s).', ...
            tEq, S.t(end));
    end

    v2 = S.VX(late, :).^2 + S.VY(late, :).^2;
    sig.vLate = sqrt(v2(:));
    sig.kin = mean(v2(:)) / 2;

    sig.Eper = S.E(1) / N;

    if g == 0
        sig.th = sig.Eper;      % flat podium: all energy is kinetic
    else
        energy_gap = @(s2) s2 + g * mean_height(cfg, s2) - sig.Eper;

        % The answer lies between Eper (all pucks at y = 0) and
        % Eper + g*Re (all pucks at the bottom), since -Re < <y> < 0.
        upper = sig.Eper + g * Re;
        if sig.Eper > 0
            sig.th = fzero(energy_gap, [sig.Eper, upper]);
        else
            sig.th = fzero(energy_gap, upper);
        end
    end

    sig.ratio = sig.kin / sig.th;

end


function my = mean_height(cfg, s2)

    H = heightTheoryC(cfg, s2);
    my = H.meanY;

end
