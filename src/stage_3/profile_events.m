function [value, isterminal, direction] = projectile_events(~, state, max_altitude)
    % Detects ground impact and upper altitude boundary.
    %
    % State ordering: [x; y; z; vx; vy; vz]
    %
    % Event 1: Projectile reaches ground while descending.
    % Event 2: Projectile exceeds maximum supported altitude.

    altitude = state(2);

    value = [
        altitude;
        altitude - max_altitude
    ];

    % Terminate integration when either event occurs.
    isterminal = [1; 1];

    % Ground: downward crossing.
    % Upper boundary: upward crossing.
    direction = [-1; 1];
end