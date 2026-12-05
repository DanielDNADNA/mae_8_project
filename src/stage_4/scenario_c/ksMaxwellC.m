function D = ksMaxwellC(v, s2)
    % Kolmogorov-Smirnov distance between a sample of speeds v and the
    % 2D Maxwell-Boltzmann distribution
    %     F(v) = 1 - exp(-v^2 / (2 s2)),   pdf f(v) = (v/s2) exp(-v^2/(2 s2)).
    % D = 0 means identical. For n independent samples D is typically
    % below cfg.C_ksNoise/sqrt(n); recorded speeds are correlated in
    % time, so the real noise level is higher than this.

    v = sort(v(:));
    n = numel(v);

    if n == 0
        D = NaN;
        return;
    end

    F = 1 - exp(-v.^2 / (2 * s2));
    D = max(max((1:n)' / n - F), max(F - (0:n - 1)' / n));

end
