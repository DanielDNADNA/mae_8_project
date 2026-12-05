function [W, B] = podiumToWorld(cfg, x, y)
    % Converts points on the tilted podium surface to the Stage 3 world
    % frame used by the launcher.
    %
    % World frame (same as Stage 3): x = East, y = Up (altitude),
    % z = North. The launcher is at the origin. Azimuth is measured from
    % +x (East) toward +z (North).
    %
    % Podium frame: origin at the podium centre, x across the slope
    % (horizontal), y up the slope along the surface.
    %
    % Placement, all from config_project.m:
    %   cfg.C_center            podium centre (default: Stage 3 target x, y, z)
    %   cfg.C_tiltDeg           tilt of the surface
    %   cfg.C_downhillAzimuthDeg horizontal direction of downhill (default:
    %                           toward the launcher, so the pucks gather
    %                           on the side facing it)
    %
    % Inputs:
    %   cfg  - config_project()
    %   x, y - podium coordinates [m] (same number of elements)
    %
    % Outputs:
    %   W - world coordinates, 3 x n [m]
    %   B - frame vectors (3 x 1 unit vectors in world coordinates):
    %       B.ex across the slope, B.ey up the slope, B.n surface normal
    %       (pointing up), with B.ex x B.ey = B.n; B.center as used

    B = podium_basis(cfg);

    x = x(:)';
    y = y(:)';

    if numel(x) ~= numel(y)
        error('x and y must have the same number of elements.');
    end

    W = B.center + B.ex * x + B.ey * y;

end


function B = podium_basis(cfg)

    up = [0; 1; 0];

    downhill = [cosd(cfg.C_downhillAzimuthDeg); 0; sind(cfg.C_downhillAzimuthDeg)];
    uphill = -downhill;

    c = cosd(cfg.C_tiltDeg);
    s = sind(cfg.C_tiltDeg);

    B.ex = [-uphill(3); 0; uphill(1)];      % horizontal, across the slope
    B.ey = c * uphill + s * up;             % up the slope
    B.n = c * up - s * uphill;              % surface normal
    B.center = cfg.C_center(:);

end
