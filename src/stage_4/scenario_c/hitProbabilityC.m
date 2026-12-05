function HP = hitProbabilityC(S, aimXY, tEq, s2)
    % Probability that a shot landing at a podium point hits a puck.
    %
    % Hit criterion (same as the Stage 5 collision check): the distance
    % from the impact point to a puck centre is less than
    % C_puckR + C_projectileR (C_projectileR = sqrt(A/pi), A = Stage 2
    % projectile cross-section area).
    %
    % Every record with t >= tEq is one possible fire time (Monte Carlo
    % over fire times). If cfg.C_aimSigma > 0 the impact point is also
    % scattered by a random aiming error (seed cfg.C_seed).
    %
    % Inputs:
    %   S     - simulation from simulateScenarioC (settings from S.cfg)
    %   aimXY - aim points in the podium frame, M x 2 [m]
    %   tEq   - only fire at t >= tEq [s] (steady state)
    %   s2    - (optional) sigma^2 for the theory estimate HP.pModel
    %
    % Output HP:
    %   HP.p       - hit probability for each aim point (M x 1)
    %   HP.nShots  - number of simulated shots per aim point
    %   HP.conv    - convergence for the first aim point:
    %                .n (shots), .p (running estimate), .se (std. error
    %                assuming independent shots)
    %   HP.pModel  - theory estimate 1 - exp(-N * integral of rho over
    %                the hit disk), Boltzmann density, independent pucks
    %                (integrated on a C_hitModelGrid x C_hitModelGrid grid)

    if nargin < 4
        s2 = [];
    end

    cfg = S.cfg;
    N = cfg.C_numPucks;
    Re = cfg.C_arenaR - cfg.C_puckR;
    hitR = cfg.C_puckR + cfg.C_projectileR;     % puck + projectile radius [m]

    if size(aimXY, 2) ~= 2
        error('aimXY must be M x 2 (podium x, y).');
    end

    late = S.t >= tEq;
    X = S.X(late, :);
    Y = S.Y(late, :);
    nShots = size(X, 1);

    if nShots == 0
        error('No records after tEq = %g s.', tEq);
    end

    if cfg.C_aimSigma > 0
        rng(cfg.C_seed);
        errX = cfg.C_aimSigma * randn(nShots, 1);
        errY = cfg.C_aimSigma * randn(nShots, 1);
    else
        errX = zeros(nShots, 1);
        errY = zeros(nShots, 1);
    end

    M = size(aimXY, 1);
    HP.p = zeros(M, 1);

    for m = 1:M
        ix = aimXY(m, 1) + errX;
        iy = aimXY(m, 2) + errY;
        hit = any((X - ix).^2 + (Y - iy).^2 < hitR^2, 2);
        HP.p(m) = mean(hit);

        if m == 1
            n = (1:nShots)';
            HP.conv.n = n;
            HP.conv.p = cumsum(hit) ./ n;
            HP.conv.se = sqrt(HP.conv.p .* (1 - HP.conv.p) ./ n);
        end
    end

    HP.nShots = nShots;
    HP.aimXY = aimXY;

    %% Theory estimate (optional)

    if ~isempty(s2)
        HP.pModel = zeros(M, 1);
        u = linspace(-1, 1, cfg.C_hitModelGrid);    % unit disk grid
        [U, V] = meshgrid(u, u);
        inDisk = U.^2 + V.^2 <= 1;
        dA = (hitR * (u(2) - u(1)))^2;

        for m = 1:M
            xs = aimXY(m, 1) + hitR * U(inDisk);
            ys = aimXY(m, 2) + hitR * V(inDisk);
            H = heightTheoryC(cfg, s2, ys);
            rho = H.rho .* (hypot(xs, ys) <= Re);
            HP.pModel(m) = 1 - exp(-N * sum(rho) * dA);
        end
    end

end
