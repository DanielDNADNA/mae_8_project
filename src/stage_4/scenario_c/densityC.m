function D = densityC(S, tEq, s2)
    % Steady-state puck density on the podium, p(x, y), compared with the
    % Boltzmann (barometric) theory rho ~ exp(-g*y/sigma^2).
    % D.map is the density Stage 5 uses to choose where to aim.
    %
    % Inputs:
    %   S   - simulation from simulateScenarioC
    %   tEq - statistics use t >= tEq [s]
    %   s2  - sigma^2 for the theory curves [m^2/s^2]
    %         (sig.th from sigma2C: the point-puck prediction)
    %
    % Settings from S.cfg (config_project): C_nBinsY, C_nBins2D,
    % C_fitRange, C_edgeCells, C_plotGrid (and C_theoryGrid via
    % heightTheoryC).
    %
    % Output D (podium frame, x across, y up the slope):
    %   1D profile along the slope
    %     D.yc       - bin centres [m]
    %     D.pY       - pdf of a puck's height y [1/m]
    %     D.rho      - areal density at height y, normalised so that
    %                  its integral over the podium is 1 [1/m^2]
    %     D.pYth, D.rhoTh - theory at D.yc
    %     D.yFine, D.pYthFine - theory pdf on a fine grid (for plots)
    %     D.valid    - bins used for the straight-line fit
    %     D.fit      - polyfit of log(rho) vs y
    %     D.sig2slope - sigma^2 implied by the density slope (-g/slope)
    %   Summary numbers
    %     D.meanY, D.meanYth     - mean height, simulation and theory [m]
    %     D.ratioBT, D.ratioBTth - P(y < -cut)/P(y > cut), cut = C_ratioCut*Re
    %   2D map
    %     D.xc       - bin centres, same for x and y [m]
    %     D.map      - p(x, y) for ONE puck [1/m^2]; rows = y, cols = x;
    %                  NaN outside the podium. N*D.map is the expected
    %                  number of pucks per unit area.
    %     D.mapTh    - theory on the same grid
    %     D.dA       - area of one cell [m^2]
    %   D.x, D.y     - all puck positions used (t >= tEq)

    cfg = S.cfg;
    Re = cfg.C_arenaR - cfg.C_puckR;
    g = cfg.g * sind(cfg.C_tiltDeg);

    late = S.t >= tEq;
    if ~any(late)
        error('tEq = %g s is after the end of the run.', tEq);
    end

    D.x = reshape(S.X(late, :), [], 1);
    D.y = reshape(S.Y(late, :), [], 1);
    D.s2 = s2;

    %% 1D profile along the slope

    eY = linspace(-Re, Re, cfg.C_nBinsY + 1)';
    D.yc = (eY(1:end - 1) + eY(2:end)) / 2;
    dY = eY(2) - eY(1);

    counts = histcounts(D.y, eY)';
    D.pY = counts / (sum(counts) * dY);

    width = 2 * sqrt(Re^2 - D.yc.^2);           % chord width at height y
    D.rho = D.pY ./ width;

    H = heightTheoryC(cfg, s2, D.yc);
    D.pYth = H.pdfY;
    D.rhoTh = H.rho;

    D.yFine = linspace(-Re, Re, cfg.C_plotGrid)';
    Hf = heightTheoryC(cfg, s2, D.yFine);
    D.pYthFine = Hf.pdfY;

    % Fit log(rho) = a*y + b away from the edge bins (chord width changes
    % fast there).
    D.valid = abs(D.yc) < cfg.C_fitRange * Re & counts > 0;
    D.fit = polyfit(D.yc(D.valid), log(D.rho(D.valid)), 1);

    if g > 0
        D.sig2slope = -g / D.fit(1);
    else
        D.sig2slope = NaN;      % flat podium: no slope to measure
    end

    %% Summary numbers

    D.meanY = mean(D.y);
    D.meanYth = H.meanY;
    cut = cfg.C_ratioCut * Re;
    D.ratioBT = sum(D.y < -cut) / max(sum(D.y > cut), 1);
    D.ratioBTth = H.ratioBT;

    %% 2D map

    e2 = linspace(-Re, Re, cfg.C_nBins2D + 1);
    D.xc = (e2(1:end - 1) + e2(2:end)) / 2;
    d2 = e2(2) - e2(1);
    D.dA = d2^2;

    [XX, YY] = meshgrid(D.xc, D.xc);
    inside = hypot(XX, YY) <= Re - cfg.C_edgeCells * d2;   % skip cells cut by the wall

    counts2 = histcounts2(D.x, D.y, e2, e2)';  % rows = y, cols = x
    D.map = counts2 / (numel(D.x) * D.dA);
    D.map(~inside) = NaN;

    Ht = heightTheoryC(cfg, s2, YY);
    D.mapTh = Ht.rho;
    D.mapTh(~inside) = NaN;

    D.inside = inside;

end
