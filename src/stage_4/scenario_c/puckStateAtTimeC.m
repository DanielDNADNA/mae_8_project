function st = puckStateAtTimeC(S, tq)
    % Puck states at any time(s) tq, for Stage 5 (e.g. fire time plus
    % projectile flight time).
    %
    % Each state is found by exact free flight from the last record at or
    % before tq. Collisions inside one record interval (cfg.C_recDt) are
    % not re-simulated, so keep C_recDt small. Positions that would land
    % past the wall are put back on it.
    %
    % Inputs:
    %   S  - simulation from simulateScenarioC (settings from S.cfg)
    %   tq - query times [s], within [S.t(1), S.t(end)]
    %
    % Output st (one row per query time, one column per puck):
    %   st.t          - query times (column)                [s]
    %   st.x, st.y    - puck centres, podium frame           [m]
    %   st.vx, st.vy  - velocities, podium frame             [m/s]
    %   st.world      - puck centres on the podium surface in the Stage 3
    %                   world frame [x East, y Up, z North],
    %                   size 3 x N x numel(tq) [m]
    %
    % Stage 5 hit test: a puck is hit if
    %   norm(projectile_position - st.world(:, j, q)) < cfg.C_puckR + cfg.C_projectileR

    cfg = S.cfg;
    N = cfg.C_numPucks;
    Re = cfg.C_arenaR - cfg.C_puckR;
    g = cfg.g * sind(cfg.C_tiltDeg);

    tq = tq(:);

    if any(tq < S.t(1) | tq > S.t(end))
        error('Query time outside the simulated run [%g, %g] s.', ...
            S.t(1), S.t(end));
    end

    k = sum(S.t' <= tq, 2);             % last record at or before tq
    h = tq - S.t(k);                    % time since that record

    st.t = tq;
    st.x = S.X(k, :) + S.VX(k, :) .* h;
    st.y = S.Y(k, :) + S.VY(k, :) .* h - 0.5 * g * h.^2;
    st.vx = S.VX(k, :);
    st.vy = S.VY(k, :) - g * h;

    % Keep centres inside the reachable disk
    rr = hypot(st.x, st.y);
    past = rr > Re;
    st.x(past) = st.x(past) ./ rr(past) * Re;
    st.y(past) = st.y(past) ./ rr(past) * Re;

    % World coordinates of the puck centres
    nQ = numel(tq);
    st.world = zeros(3, N, nQ);

    for q = 1:nQ
        st.world(:, :, q) = podiumToWorld(cfg, st.x(q, :), st.y(q, :));
    end

end
