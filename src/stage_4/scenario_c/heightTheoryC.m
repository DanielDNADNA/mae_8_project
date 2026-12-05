function H = heightTheoryC(cfg, s2, y)
    % Point-puck (ideal gas) theory for pucks on the tilted podium.
    % In equilibrium the areal density is the Boltzmann (barometric) law
    %     rho(x, y) = exp(-g*y/s2) / Z   inside the disk x^2 + y^2 <= Re^2,
    % where s2 = sigma^2 = kT/m, g is the along-slope gravity and
    % Re = C_arenaR - C_puckR.
    %
    % Inputs:
    %   cfg - config_project() (uses g, C_tiltDeg, C_arenaR, C_puckR, C_ratioCut,
    %         C_theoryGrid)
    %   s2  - sigma^2 [m^2/s^2]
    %   y   - (optional) heights at which to evaluate pdfY and rho [m]
    %
    % Output H:
    %   H.meanY   - mean height <y> [m]
    %   H.ratioBT - P(y < -cut) / P(y > cut), cut = C_ratioCut*Re,
    %               the downhill/uphill contrast
    %   H.pdfY    - pdf of the height y at the given y [1/m]
    %   H.rho     - areal density at the given y [1/m^2], with
    %               integral of rho over the disk = 1

    Re = cfg.C_arenaR - cfg.C_puckR;
    g = cfg.g * sind(cfg.C_tiltDeg);

    yy = linspace(-Re, Re, cfg.C_theoryGrid)';
    width = 2 * sqrt(max(Re^2 - yy.^2, 0));     % chord width at height yy
    boltz = exp(-g * (yy + Re) / s2);           % shifted to avoid overflow

    Z = trapz(yy, width .* boltz);

    H.meanY = trapz(yy, yy .* width .* boltz) / Z;

    lower = yy <= -cfg.C_ratioCut * Re;
    upper = yy >= cfg.C_ratioCut * Re;
    H.ratioBT = trapz(yy(lower), width(lower) .* boltz(lower)) / ...
        trapz(yy(upper), width(upper) .* boltz(upper));

    if nargin >= 3 && ~isempty(y)
        b = exp(-g * (y + Re) / s2);
        H.pdfY = 2 * sqrt(max(Re^2 - y.^2, 0)) .* b / Z;
        H.rho = (abs(y) <= Re) .* b / Z;
    else
        H.pdfY = [];
        H.rho = [];
    end

end
