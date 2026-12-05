function S = simulateScenarioC(cfg, state0)
    % Simulates identical frictionless pucks on a tilted circular podium.
    % All collisions (puck-wall and puck-puck) are elastic.
    %
    % Usage:
    %   cfg = config_project();
    %   S = simulateScenarioC(cfg)          % random start: every puck has speed
    %                                    % cfg.C_v0, random direction
    %   S = simulateScenarioC(cfg, state0)  % start from a given state:
    %                                    % state0.x, .y, .vx, .vy (N x 1)
    %
    % Every number comes from config_project.m:
    %   g (Stage 1) and the Scenario C values C_arenaR, C_puckR,
    %   C_numPucks, C_v0, C_tiltDeg, C_startGap, C_maxTries, C_T, C_dt,
    %   C_recDt, C_seed, C_maxStepFrac.
    % To change a run (e.g. Monte Carlo), change cfg first:
    %   cfg.C_seed = 7;  S = simulateScenarioC(cfg);
    %
    % Podium frame: origin at the podium centre, x across the slope,
    % y up the slope. Along-slope gravity is g*sind(C_tiltDeg), toward -y.
    %
    % Output S (one row per record, one column per puck):
    %   S.t        - record times [s]                           (nRec x 1)
    %   S.X, S.Y   - puck-centre positions, podium frame [m]    (nRec x N)
    %   S.VX, S.VY - velocities [m/s]                           (nRec x N)
    %   S.Sp       - speeds [m/s]                               (nRec x N)
    %   S.E        - total energy per unit mass, KE + PE,
    %                summed over pucks [m^2/s^2]                (nRec x 1)
    %   S.nWall    - number of wall collisions
    %   S.nPair    - number of puck-puck collisions
    %   S.cfg      - the configuration used (all analysis functions read
    %                their settings from here)
    %
    % Method: fixed time step cfg.C_dt.
    %   - Free flight under constant along-slope gravity is integrated
    %     exactly.
    %   - A puck found past the wall is reflected and put back on the
    %     wall. This position correction changes its potential energy, so
    %     the same amount is taken from its kinetic energy: total energy is
    %     conserved to round-off (without this the system slowly heats up).
    %   - Overlapping pucks exchange the normal part of their relative
    %     velocity (equal-mass elastic collision) and are pushed apart
    %     symmetrically, which leaves the total potential energy unchanged.

    %% Parameters from config_project

    N = cfg.C_numPucks;
    r = cfg.C_puckR;
    Re = cfg.C_arenaR - cfg.C_puckR;        % puck centres stay within Re
    dt = cfg.C_dt;
    g = cfg.g * sind(cfg.C_tiltDeg);        % along-slope gravity [m/s^2]

    if ~(r > 0 && r < cfg.C_arenaR)
        error('Need 0 < C_puckR < C_arenaR.');
    end

    if cfg.C_recDt < dt
        error('C_recDt (%g s) must be at least C_dt (%g s).', cfg.C_recDt, dt);
    end

    % Fastest possible puck: all energy kinetic at the bottom of the
    % podium (drop of 2*Re along the slope). It should not move more than
    % C_maxStepFrac puck radii per step, or collisions can be missed.
    vMax = sqrt(cfg.C_v0^2 + 2 * g * (2 * Re));
    if vMax * dt > cfg.C_maxStepFrac * r
        warning(['C_dt = %g s may be too large: a fast puck moves %.2f ', ...
            'puck radii per step.'], dt, vMax * dt / r);
    end

    %% Initial state

    if nargin < 2 || isempty(state0)
        [x, y, vx, vy] = random_start(cfg, Re);
    else
        x = state0.x(:);
        y = state0.y(:);
        vx = state0.vx(:);
        vy = state0.vy(:);

        if any([numel(x), numel(y), numel(vx), numel(vy)] ~= N)
            error('state0 fields must each have C_numPucks = %d elements.', N);
        end
    end

    %% Setup

    nSteps = round(cfg.C_T / dt);
    recEvery = round(cfg.C_recDt / dt);
    nRec = floor(nSteps / recEvery) + 1;

    X = zeros(nRec, N);
    Y = X;
    VX = X;
    VY = X;
    E = zeros(nRec, 1);

    iR = 1;
    X(1, :) = x';
    Y(1, :) = y';
    VX(1, :) = vx';
    VY(1, :) = vy';
    E(1) = 0.5 * sum(vx.^2 + vy.^2) + g * sum(y);

    pairMask = triu(true(N), 1);
    twoR2 = (2 * r)^2;
    nWall = 0;
    nPair = 0;

    %% Time stepping

    for step = 1:nSteps

        % Free flight (exact for constant acceleration)
        x = x + vx * dt;
        y = y + vy * dt - 0.5 * g * dt^2;
        vy = vy - g * dt;

        % Wall collisions
        rr2 = x.^2 + y.^2;
        out = find(rr2 > Re^2);

        if ~isempty(out)
            d = sqrt(rr2(out));
            nx = x(out) ./ d;
            ny = y(out) ./ d;

            vn = vx(out) .* nx + vy(out) .* ny;
            moving_out = vn > 0;

            vx(out(moving_out)) = vx(out(moving_out)) - ...
                2 * vn(moving_out) .* nx(moving_out);
            vy(out(moving_out)) = vy(out(moving_out)) - ...
                2 * vn(moving_out) .* ny(moving_out);
            nWall = nWall + nnz(moving_out);

            % Put the puck back on the wall and pay for the change in
            % potential energy with kinetic energy.
            y_old = y(out);
            x(out) = nx * Re;
            y(out) = ny * Re;

            v2 = vx(out).^2 + vy(out).^2;
            scale = sqrt(max(v2 - 2 * g * (y(out) - y_old), 0) ./ ...
                max(v2, eps));
            vx(out) = vx(out) .* scale;
            vy(out) = vy(out) .* scale;
        end

        % Puck-puck collisions
        if N > 1
            [I, J] = find(((x - x.').^2 + (y - y.').^2 < twoR2) & pairMask);

            for q = 1:numel(I)
                i = I(q);
                j = J(q);

                dx = x(i) - x(j);
                dy = y(i) - y(j);
                d = hypot(dx, dy);

                if d == 0
                    continue;   % exactly on top of each other: no normal
                end

                nx = dx / d;
                ny = dy / d;
                vn = (vx(i) - vx(j)) * nx + (vy(i) - vy(j)) * ny;

                if vn < 0       % approaching: swap normal components
                    vx(i) = vx(i) - vn * nx;
                    vy(i) = vy(i) - vn * ny;
                    vx(j) = vx(j) + vn * nx;
                    vy(j) = vy(j) + vn * ny;
                    nPair = nPair + 1;
                end

                % Push apart symmetrically to remove the overlap
                overlap = (2 * r - d) / 2;
                x(i) = x(i) + overlap * nx;
                y(i) = y(i) + overlap * ny;
                x(j) = x(j) - overlap * nx;
                y(j) = y(j) - overlap * ny;
            end
        end

        % Record
        if mod(step, recEvery) == 0
            iR = iR + 1;
            X(iR, :) = x';
            Y(iR, :) = y';
            VX(iR, :) = vx';
            VY(iR, :) = vy';
            E(iR) = 0.5 * sum(vx.^2 + vy.^2) + g * sum(y);
        end

    end

    %% Output

    S.t = (0:nRec - 1)' * recEvery * dt;
    S.X = X;
    S.Y = Y;
    S.VX = VX;
    S.VY = VY;
    S.Sp = hypot(VX, VY);
    S.E = E;
    S.nWall = nWall;
    S.nPair = nPair;
    S.cfg = cfg;

end


function [x, y, vx, vy] = random_start(cfg, Re)
    % Random non-overlapping positions inside the podium (centres at
    % least C_startGap puck radii apart); every puck has speed C_v0 in a
    % random direction.

    rng(cfg.C_seed);

    N = cfg.C_numPucks;
    x = zeros(N, 1);
    y = zeros(N, 1);
    k = 0;
    tries = 0;

    while k < N
        tries = tries + 1;
        if tries > cfg.C_maxTries
            error('Could not place %d non-overlapping pucks.', N);
        end

        rho = Re * sqrt(rand);          % uniform over the disk
        a = 2 * pi * rand;
        xn = rho * cos(a);
        yn = rho * sin(a);

        if k == 0 || all(hypot(x(1:k) - xn, y(1:k) - yn) > ...
                cfg.C_startGap * cfg.C_puckR)
            k = k + 1;
            x(k) = xn;
            y(k) = yn;
        end
    end

    angle = 2 * pi * rand(N, 1);
    vx = cfg.C_v0 * cos(angle);
    vy = cfg.C_v0 * sin(angle);

end
