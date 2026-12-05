function [x, y, height] = worldToPodium(cfg, W)
    % Converts Stage 3 world points to podium coordinates (inverse of
    % podiumToWorld). Placement from cfg.C_center, cfg.C_tiltDeg and
    % cfg.C_downhillAzimuthDeg.
    %
    % Inputs:
    %   cfg - config_project()
    %   W   - world points, 3 x n [m] (x East, y Up, z North)
    %
    % Outputs:
    %   x, y   - podium coordinates of the point's projection onto the
    %            podium plane (1 x n) [m]
    %   height - signed distance above the podium plane (1 x n) [m];
    %            a projectile reaches the surface when height = 0

    if size(W, 1) ~= 3
        error('W must be 3 x n (rows: x East, y Up, z North).');
    end

    [~, B] = podiumToWorld(cfg, 0, 0);

    rel = W - B.center;

    x = B.ex' * rel;
    y = B.ey' * rel;
    height = B.n' * rel;

end
