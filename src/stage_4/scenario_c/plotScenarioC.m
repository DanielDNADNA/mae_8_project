function figs = plotScenarioC(res, out_dir)
    % Plots the Scenario C results (simulation vs theory) and, if out_dir
    % is given, saves every figure as PNG plus one combined PDF.
    %
    % Inputs:
    %   res - results struct built by scenarioC_main:
    %         .cfg (config_project)
    %         .S .tEq .sig .speed .steady .dens     (required)
    %         .study (struct array, optional) .hit (optional)
    %   out_dir - (optional) folder for the exported figures
    %
    % Output:
    %   figs - handles of the figures

    cfg = res.cfg;
    R = cfg.C_arenaR;
    S = res.S;
    sig = res.sig;
    SD = res.speed;
    D = res.dens;
    ST = res.steady;

    theta = linspace(0, 2 * pi, cfg.C_plotGrid);
    figs = gobjects(0);

    %% Figure 1: speed distribution vs time

    fig = figure('Name', 'Stage 4C Fig 1 - Speed distribution vs time', ...
        'Color', 'w', 'Position', [60 80 1250 450]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

    ax = nexttile(tl);
    imagesc(ax, SD.tC, SD.vC, SD.M);
    set(ax, 'YDir', 'normal');
    colormap(ax, parula);
    caxis(ax, [0, cfg.C_mapColorMax * max(SD.fMB)]);
    cb = colorbar(ax);
    cb.Label.String = 'Probability density (s/m)';
    hold(ax, 'on');
    yline(ax, SD.meanSpeedMB, 'w--', 'MB mean speed', 'LineWidth', 1.5);
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'Speed (m/s)');
    title(ax, '1a  Speed distribution vs time (all pucks start at v_0)');

    ax = nexttile(tl);
    semilogy(ax, SD.tC, SD.ks, 'o-', 'LineWidth', 1.2);
    hold(ax, 'on');
    grid(ax, 'on');
    yline(ax, SD.noise, 'k--', 'independent-sample noise level');
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'KS distance to Maxwell-Boltzmann');
    title(ax, '1b  How close to Maxwell-Boltzmann (lower = closer)');

    figs(end + 1) = fig;

    %% Figure 2: speed histograms at several times

    fig = figure('Name', 'Stage 4C Fig 2 - Speed histograms', ...
        'Color', 'w', 'Position', [60 60 1350 620]);
    nSnap = numel(SD.snap);
    tl = tiledlayout(fig, 2, ceil(nSnap / 2), 'TileSpacing', 'compact');
    title(tl, ['Fig. 2  Speed histograms (blue) vs Maxwell-Boltzmann ', ...
        'at the measured \sigma^2 (red)']);

    for k = 1:nSnap
        ax = nexttile(tl);
        histogram(ax, SD.snap(k).v, 'BinEdges', SD.edges, ...
            'Normalization', 'pdf', 'FaceColor', [.3 .6 .9]);
        hold(ax, 'on');
        plot(ax, SD.vv, SD.fMB, 'r', 'LineWidth', 1.5);
        ylim(ax, [0, cfg.C_histYMax * max(SD.fMB)]);
        xlim(ax, [0, SD.edges(end)]);
        title(ax, sprintf('%s,  KS = %.3f', SD.snap(k).label, SD.snap(k).ks));
        xlabel(ax, 'Speed (m/s)');
        ylabel(ax, 'pdf (s/m)');
        if k == 1
            legend(ax, 'simulation', 'Maxwell-Boltzmann');
        end
    end

    figs(end + 1) = fig;

    %% Figure 3: steady-state detection

    fig = figure('Name', 'Stage 4C Fig 3 - Steady state', ...
        'Color', 'w', 'Position', [60 80 1250 450]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

    ax = nexttile(tl);
    plot(ax, ST.tC, ST.ke, '.', 'Color', [.6 .6 .6]);
    hold(ax, 'on');
    grid(ax, 'on');
    plot(ax, ST.tC, ST.keSmooth, 'b', 'LineWidth', 1.5);
    yline(ax, ST.keRef, 'k--', 'late-time level');
    yline(ax, sig.th, 'r:', 'point-puck theory', 'LineWidth', 1.5);
    mark_steady(ax, ST.tSteady, res.tEq);
    xlabel(ax, 'Time (s)');
    ylabel(ax, '<v^2>/2  (m^2/s^2)');
    title(ax, '3a  Kinetic energy per puck (temperature)');

    ax = nexttile(tl);
    semilogy(ax, ST.tC, ST.ks, '.', 'Color', [.6 .6 .6]);
    hold(ax, 'on');
    grid(ax, 'on');
    semilogy(ax, ST.tC, ST.ksSmooth, 'b', 'LineWidth', 1.5);
    yline(ax, ST.ksRef, 'k--', 'late-time level');
    mark_steady(ax, ST.tSteady, res.tEq);
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'KS distance (shape only)');
    title(ax, '3b  Speed-distribution shape vs Maxwell-Boltzmann');

    figs(end + 1) = fig;

    %% Figure 4: density map and profile (simulation)

    cLim = [0, max([D.map(:); D.mapTh(:)], [], 'omitnan')];

    fig = figure('Name', 'Stage 4C Fig 4 - Puck density', ...
        'Color', 'w', 'Position', [60 80 1200 470]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

    ax = nexttile(tl);
    imagesc(ax, D.xc, D.xc, D.map, 'AlphaData', ~isnan(D.map));
    set(ax, 'YDir', 'normal');
    axis(ax, 'equal', 'tight');
    hold(ax, 'on');
    colormap(ax, hot);
    caxis(ax, cLim);
    cb = colorbar(ax);
    cb.Label.String = 'p(x, y) for one puck (1/m^2)';
    plot(ax, R * cos(theta), R * sin(theta), 'c', 'LineWidth', 1.5);
    xlabel(ax, 'Cross-slope Position (m)');
    ylabel(ax, 'Up-slope Position (m)  (bottom = downhill)');
    title(ax, '4a  Time-averaged puck density (simulation)');

    ax = nexttile(tl);
    plot(ax, D.yc(D.valid), D.rho(D.valid), 'bo-', ...
        'MarkerFaceColor', 'b', 'LineWidth', 1.2);
    grid(ax, 'on');
    xlabel(ax, 'Up-slope Position y (m)  (left = downhill)');
    ylabel(ax, 'Areal density (1/m^2)');
    title(ax, '4b  Density along the slope');

    figs(end + 1) = fig;

    %% Figure 5: simulation vs theory

    fig = figure('Name', 'Stage 4C Fig 5 - Simulation vs theory', ...
        'Color', 'w', 'Position', [50 40 1250 800]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
    title(tl, sprintf(['Fig. 5  Simulation vs theory (t \\geq %g s);  ', ...
        '\\sigma^2: kinetic %.3f, density slope %.3f, point-puck ', ...
        'theory %.3f m^2/s^2'], res.tEq, sig.kin, D.sig2slope, sig.th));

    ax = nexttile(tl);
    histogram(ax, SD.vLate, 'BinEdges', SD.edges, ...
        'Normalization', 'pdf', 'FaceColor', [.3 .6 .9]);
    hold(ax, 'on');
    grid(ax, 'on');
    plot(ax, SD.vv, SD.fMB, 'r', 'LineWidth', 2);
    xlabel(ax, 'Speed (m/s)');
    ylabel(ax, 'pdf (s/m)');
    legend(ax, 'simulation', ...
        '2D Maxwell-Boltzmann  f=(v/\sigma^2)e^{-v^2/2\sigma^2}');
    title(ax, sprintf('5a  Speed vs Maxwell-Boltzmann (measured \\sigma^2), KS = %.3f', ...
        SD.ksLate));

    ax = nexttile(tl);
    semilogy(ax, D.yc(D.valid), D.rho(D.valid), 'bo', 'MarkerFaceColor', 'b');
    hold(ax, 'on');
    grid(ax, 'on');
    semilogy(ax, D.yc, D.rhoTh, 'r', 'LineWidth', 2);
    semilogy(ax, D.yc, exp(polyval(D.fit, D.yc)), 'k--');
    xlabel(ax, 'Up-slope Position y (m)  (left = downhill)');
    ylabel(ax, 'Areal density (1/m^2)');
    legend(ax, 'simulation', 'theory \rho \propto e^{-g y/\sigma^2}', ...
        'straight-line fit', 'Location', 'northeast');
    title(ax, '5b  Density vs height (Boltzmann = straight line on log axis)');

    ax = nexttile(tl);
    imagesc(ax, D.xc, D.xc, D.mapTh, 'AlphaData', ~isnan(D.mapTh));
    set(ax, 'YDir', 'normal');
    axis(ax, 'equal', 'tight');
    hold(ax, 'on');
    colormap(ax, hot);
    caxis(ax, cLim);
    colorbar(ax);
    plot(ax, R * cos(theta), R * sin(theta), 'c', 'LineWidth', 1.5);
    xlabel(ax, 'Cross-slope Position (m)');
    ylabel(ax, 'Up-slope Position (m)');
    title(ax, '5c  Theory density map (compare with 4a)');

    ax = nexttile(tl);
    eY = [D.yc - (D.yc(2) - D.yc(1)) / 2; D.yc(end) + (D.yc(2) - D.yc(1)) / 2];
    histogram(ax, D.y, 'BinEdges', eY, 'Normalization', 'pdf', ...
        'FaceColor', [.3 .6 .9]);
    hold(ax, 'on');
    grid(ax, 'on');
    plot(ax, D.yFine, D.pYthFine, 'r', 'LineWidth', 2);
    xlabel(ax, 'Up-slope Position y (m)  (left = downhill)');
    ylabel(ax, 'pdf of height (1/m)');
    legend(ax, 'simulation', 'point-puck theory', 'Location', 'north');
    title(ax, sprintf('5d  Height distribution: <y> sim %.3f m, theory %.3f m', ...
        D.meanY, D.meanYth));

    figs(end + 1) = fig;

    %% Figures 6 and 7: puck-size study

    if isfield(res, 'study') && ~isempty(res.study)
        figs(end + 1) = plot_size_study(res.study, cfg);
        figs(end + 1) = plot_size_summary(res.study);
    end

    %% Figure 8: hit probability for Stage 5

    if isfield(res, 'hit') && ~isempty(res.hit)
        figs(end + 1) = plot_hit(res.hit, cfg, theta);
    end

    %% Figure 9: energy conservation check

    fig = figure('Name', 'Stage 4C Fig 9 - Energy conservation', 'Color', 'w');
    ax = axes(fig);
    plot(ax, S.t, (S.E - S.E(1)) / abs(S.E(1)), 'k');
    grid(ax, 'on');
    xlabel(ax, 'Time (s)');
    ylabel(ax, '(E - E_0) / |E_0|');
    title(ax, sprintf(['Verification: total energy (KE + PE) drift, ', ...
        'max |drift| = %.1e'], max(abs(S.E - S.E(1))) / abs(S.E(1))));
    figs(end + 1) = fig;

    %% Export

    if nargin >= 2 && ~isempty(out_dir)
        export_figures(figs, out_dir, cfg.C_exportDPI);
    end

end


function mark_steady(ax, tSteady, tEq)

    if ~isnan(tSteady)
        xline(ax, tSteady, 'r--', sprintf('steady %.0f s', tSteady));
    end
    xline(ax, tEq, 'm:', sprintf('t_{Eq} = %g s', tEq));

end


function fig = plot_size_study(study, cfg)

    nS = numel(study);
    cols = lines(nS);
    labels = arrayfun(@(s) sprintf('r/R = %.2f', s.rR), study, ...
        'UniformOutput', false);

    fig = figure('Name', 'Stage 4C Fig 6 - Effect of puck size', ...
        'Color', 'w', 'Position', [40 60 1350 440]);
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
    title(tl, 'Fig. 6  Effect of puck size relative to podium size (r/R)');

    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    u = linspace(0, cfg.C_speedRange, cfg.C_plotGrid);
    plot(ax, u, u .* exp(-u.^2 / 2), 'k', 'LineWidth', 2);
    for k = 1:nS
        histogram(ax, study(k).vScaled, 'BinEdges', linspace(0, cfg.C_speedRange, cfg.C_speedBins + 1), ...
            'Normalization', 'pdf', 'DisplayStyle', 'stairs', ...
            'EdgeColor', cols(k, :), 'LineWidth', 1.3);
    end
    xlabel(ax, 'Scaled speed v/\sigma');
    ylabel(ax, 'pdf');
    legend(ax, [{'Maxwell-Boltzmann'}, labels]);
    title(ax, '6a  Speed shape stays Maxwell-Boltzmann?');

    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    for k = 1:nS
        s = study(k);
        eK = linspace(-s.Re, s.Re, cfg.C_sizeBinsY + 1);
        histogram(ax, s.y, 'BinEdges', eK, 'Normalization', 'pdf', ...
            'DisplayStyle', 'stairs', 'EdgeColor', cols(k, :), ...
            'LineWidth', 1.5);
        plot(ax, s.yFine, s.pYthFine, '--', 'Color', cols(k, :));
    end
    xlabel(ax, 'Up-slope Position y (m)  (left = downhill)');
    ylabel(ax, 'pdf (1/m)');
    title(ax, '6b  Height pdf (solid: sim, dashed: point-puck theory)');

    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    plot(ax, [study.rR], [study.ratioBT], 'bo-', 'LineWidth', 1.5, ...
        'MarkerFaceColor', 'b');
    plot(ax, [study.rR], [study.ratioBTth], 'rs--', 'LineWidth', 1.5, ...
        'MarkerFaceColor', 'r');
    xlabel(ax, 'r/R');
    ylabel(ax, 'Count ratio (downhill / uphill)');
    legend(ax, 'simulation', 'point-puck theory');
    title(ax, sprintf('6c  Downhill/uphill contrast (N = %d)', cfg.C_numPucks));

end


function fig = plot_size_summary(study)

    rR = [study.rR]';
    phi = [study.phi]';

    % TeX \newline, not a newline character (that would split the label
    % into two tick labels).
    tickLabels = arrayfun(@(a, b) sprintf('%.2f\\newline(\\phi=%.3f)', a, b), ...
        rR, phi, 'UniformOutput', false);

    fig = figure('Name', 'Stage 4C Fig 7 - Puck size (quantitative)', ...
        'Color', 'w', 'Position', [50 40 1250 780]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
    title(tl, ['Fig. 7  How puck size changes the distributions;  ', ...
        '\phi = area fraction covered by pucks']);

    ax = nexttile(tl);
    hold(ax, 'on');
    plot(ax, rR, [study.ks], 'bo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
    plot(ax, rR, [study.ksNoise], 'k--', 'LineWidth', 1.2);
    format_size_axis(ax, rR, tickLabels);
    ylabel(ax, 'KS distance to Maxwell-Boltzmann');
    legend(ax, 'simulation', 'independent-sample noise level', ...
        'Location', 'best');
    title(ax, '7a  Speed shape vs MB (lower = closer)');

    ax = nexttile(tl);
    hold(ax, 'on');
    plot(ax, rR, [study.sigTh], 'rs--', 'LineWidth', 1.5, 'MarkerFaceColor', 'r');
    plot(ax, rR, [study.sigKin], 'bo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
    plot(ax, rR, [study.sigSlope], 'g^-', 'LineWidth', 1.5, 'MarkerFaceColor', 'g');
    format_size_axis(ax, rR, tickLabels);
    ylabel(ax, '\sigma^2 (m^2/s^2)');
    legend(ax, 'point-puck theory (energy)', 'from kinetic energy', ...
        'from density slope', 'Location', 'best');
    title(ax, '7b  Three estimates of \sigma^2 (agree for point pucks)');

    ax = nexttile(tl);
    hold(ax, 'on');
    plot(ax, rR, [study.meanY] ./ [study.Re], 'bo-', 'LineWidth', 1.5, ...
        'MarkerFaceColor', 'b');
    plot(ax, rR, [study.meanYth] ./ [study.Re], 'rs--', 'LineWidth', 1.5, ...
        'MarkerFaceColor', 'r');
    yline(ax, 0, 'k:');
    format_size_axis(ax, rR, tickLabels);
    ylabel(ax, '<y> / R_e   (R_e = R - r;  negative = downhill)');
    legend(ax, 'simulation', 'point-puck theory', 'Location', 'best');
    title(ax, '7c  Average position along the slope');

    ax = nexttile(tl);
    plot(ax, rR, [study.rmsErr], 'mo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'm');
    format_size_axis(ax, rR, tickLabels);
    ylabel(ax, 'Relative RMS error of height pdf');
    title(ax, '7d  Disagreement with point-puck theory (higher = worse)');

end


function format_size_axis(ax, rR, tickLabels)

    grid(ax, 'on');
    xticks(ax, rR);
    xticklabels(ax, tickLabels);
    xlabel(ax, 'r/R');

end


function fig = plot_hit(hit, cfg, theta)

    fig = figure('Name', 'Stage 4C Fig 8 - Hit probability', ...
        'Color', 'w', 'Position', [60 80 1250 470]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
    title(tl, sprintf(['Fig. 8  Hit probability for one shot (hit if ', ...
        'centre distance < r + r_{proj} = %.3f m)'], cfg.C_puckR + cfg.C_projectileR));

    ax = nexttile(tl);
    imagesc(ax, hit.xg, hit.xg, hit.map, 'AlphaData', ~isnan(hit.map));
    set(ax, 'YDir', 'normal');
    axis(ax, 'equal', 'tight');
    hold(ax, 'on');
    colormap(ax, parula);
    cb = colorbar(ax);
    cb.Label.String = 'Hit probability';
    plot(ax, cfg.C_arenaR * cos(theta), cfg.C_arenaR * sin(theta), 'k', ...
        'LineWidth', 1.5);
    plot(ax, hit.best(1), hit.best(2), 'rp', 'MarkerSize', 14, ...
        'MarkerFaceColor', 'r');
    xlabel(ax, 'Aim: cross-slope position (m)');
    ylabel(ax, 'Aim: up-slope position (m)');
    title(ax, sprintf('8a  Best aim (%.2f, %.2f) m: p = %.3f (model %.3f)', ...
        hit.best(1), hit.best(2), hit.pBest, hit.pBestModel));

    ax = nexttile(tl);
    c = hit.conv;
    h1 = semilogx(ax, c.n, c.p, 'b', 'LineWidth', 1.2);
    hold(ax, 'on');
    grid(ax, 'on');
    h2 = semilogx(ax, c.n, c.p + cfg.C_errBand * c.se, 'b:');
    semilogx(ax, c.n, c.p - cfg.C_errBand * c.se, 'b:');
    yline(ax, hit.pBestModel, 'r--', 'Boltzmann model');
    xlabel(ax, 'Number of simulated shots');
    ylabel(ax, 'Estimated hit probability');
    legend(ax, [h1, h2], {'running estimate', ...
        sprintf('\\pm %g standard errors (independent shots)', cfg.C_errBand)}, ...
        'Location', 'best');
    title(ax, '8b  Convergence at the best aim point');

end


function export_figures(figs, out_dir, dpi)

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    pdf_file = fullfile(out_dir, 'stage_4C_all_figures.pdf');
    if exist(pdf_file, 'file')
        delete(pdf_file);
    end

    for i = 1:numel(figs)
        f = figs(i);
        name = regexprep(f.Name, '[^\w\-]+', '_');
        exportgraphics(f, fullfile(out_dir, [name, '.png']), 'Resolution', dpi);
        exportgraphics(f, pdf_file, 'Append', true);
    end

    fprintf('Scenario C figures saved in: %s\n', out_dir);

end
