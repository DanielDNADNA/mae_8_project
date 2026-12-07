
function [S, diagnostics] = simulateStage5ScenarioC(cfg, state0)
%SIMULATESTAGE5SCENARIOC
% Simulate multiple elastic pucks on a tilted circular podium.
%
% All Scenario C parameters are read from:
%   cfg.stage5.scenarioC
%
% Optional state0 fields:
%   x, y, vx, vy - Initial state vectors, each N-by-1.
%
% Output:
%   S.t, S.X, S.Y, S.VX, S.VY, S.Sp, S.E
%   diagnostics - Collision counts and simulation information.

    %% 1. Extract Stage 5 configuration

    if ~isfield(cfg,'stage5') || ...
            ~isfield(cfg.stage5,'scenarioC')

        error('Missing cfg.stage5.scenarioC configuration.');

    end

    c = cfg.stage5.scenarioC;

    requiredFields = { ...
        'arenaRadius', ...
        'puckRadius', ...
        'numPucks', ...
        'initialSpeed', ...
        'podiumTiltDeg', ...
        'initialSpacingFactor', ...
        'maxPlacementAttempts', ...
        'simulationTimeStep', ...
        'recordTimeStep', ...
        'simulationDuration', ...
        'randomSeed', ...
        'gravity'};

    for k = 1:numel(requiredFields)

        field = requiredFields{k};

        if ~isfield(c,field)
            error('Missing configuration: cfg.stage5.scenarioC.%s',field);
        end

    end

    %% 2. Validate configuration

    validateattributes(c.arenaRadius,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(c.puckRadius,{'numeric'}, ...
        {'real','finite','scalar','positive','<',c.arenaRadius});

    validateattributes(c.numPucks,{'numeric'}, ...
        {'real','finite','scalar','integer','positive'});

    validateattributes(c.initialSpeed,{'numeric'}, ...
        {'real','finite','scalar','nonnegative'});

    validateattributes(c.podiumTiltDeg,{'numeric'}, ...
        {'real','finite','scalar','>=',0,'<',90});

    validateattributes(c.simulationTimeStep,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(c.recordTimeStep,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(c.simulationDuration,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(c.gravity,{'numeric'}, ...
        {'real','finite','scalar','nonnegative'});

    validateattributes(c.initialSpacingFactor,{'numeric'}, ...
        {'real','finite','scalar','positive'});

    validateattributes(c.maxPlacementAttempts,{'numeric'}, ...
        {'real','finite','scalar','integer','positive'});

    validateattributes(c.randomSeed,{'numeric'}, ...
        {'real','finite','scalar','integer','nonnegative'});

    if isfield(c,'downhillAzimuthDeg')

        validateattributes(c.downhillAzimuthDeg,{'numeric'}, ...
            {'real','finite','scalar'});

    else

        c.downhillAzimuthDeg = 0;

    end

    %% 3. Resolve physical and numerical parameters

    N = c.numPucks;

    r = c.puckRadius;

    Re = c.arenaRadius-r;

    dt = c.simulationTimeStep;

    g = c.gravity*sind(c.podiumTiltDeg);

    recordDt = c.recordTimeStep;

    % Recording interval must contain an integer number of integration
    % steps so that the recorded history remains synchronized.

    recRatio = recordDt/dt;
    recEvery = round(recRatio);

    if recEvery < 1 || abs(recRatio-recEvery) > 1e-9

        error(['recordTimeStep must be an integer multiple of ' ...
            'simulationTimeStep.']);

    end

    %% 4. Initialize state

    if nargin < 2 || isempty(state0)

        [x,y,vx,vy] = randomInitialState(c,Re);

    else

        requiredStateFields = {'x','y','vx','vy'};

        for k = 1:numel(requiredStateFields)

            field = requiredStateFields{k};

            if ~isfield(state0,field)
                error('Initial state is missing field: %s',field);
            end

        end

        x = state0.x(:);
        y = state0.y(:);

        vx = state0.vx(:);
        vy = state0.vy(:);

        if any([numel(x),numel(y),numel(vx),numel(vy)] ~= N)

            error('Initial state must contain exactly %d pucks.',N);

        end

        if any(~isfinite([x;y;vx;vy]))
            error('Initial state contains non-finite values.');
        end

    end

    %% 5. Validate initial geometry

    positionTolerance = 1e-9;

    if any(hypot(x,y) > Re+positionTolerance)

        error('An initial puck is outside the effective arena.');

    end

    dx = x-x.';
    dy = y-y.';

    initialDistances = hypot(dx,dy);

    overlapMask = triu( ...
        initialDistances < 2*r-positionTolerance,1);

    if any(overlapMask(:))

        error('Initial puck positions contain overlapping pairs.');

    end

    %% 6. Configure simulation and recording

    nStepsExact = c.simulationDuration/dt;

    nSteps = round(nStepsExact);

    if abs(nStepsExact-nSteps) > 1e-8

        error(['simulationDuration must be an integer multiple of ' ...
            'simulationTimeStep.']);

    end

    if mod(nSteps,recEvery) ~= 0

        error(['simulationDuration must end on a recording time. ' ...
            'Adjust simulationDuration or recordTimeStep.']);

    end

    nRec = nSteps/recEvery+1;

    %% 7. Preallocate synchronized histories

    X = zeros(nRec,N);
    Y = zeros(nRec,N);

    VX = zeros(nRec,N);
    VY = zeros(nRec,N);

    E = zeros(nRec,1);

    X(1,:) = x.';
    Y(1,:) = y.';

    VX(1,:) = vx.';
    VY(1,:) = vy.';

    E(1) = 0.5*sum(vx.^2+vy.^2)+g*sum(y);

    %% 8. Initialize diagnostics

    diagnostics = struct();

    diagnostics.numPucks = N;
    diagnostics.numSteps = nSteps;

    diagnostics.timeStep = dt;
    diagnostics.recordTimeStep = recordDt;

    diagnostics.endTime = c.simulationDuration;

    diagnostics.wallCollisionCount = 0;
    diagnostics.pairCollisionCount = 0;

    %% 9. Prepare pair-collision detection

    pairMask = triu(true(N),1);

    twoR2 = (2*r)^2;

    %% 10. Advance all pucks

    fprintf('\nSimulating Stage 5 Scenario C...\n');

    fprintf('Pucks: %d\n',N);
    fprintf('Integration steps: %d\n',nSteps);
    fprintf('Simulation duration: %.3f s\n',c.simulationDuration);

    iR = 1;

    for step = 1:nSteps

        %% 10A. Exact free flight under constant gravity

        x = x+vx*dt;

        y = y+vy*dt-0.5*g*dt^2;

        vy = vy-g*dt;

        %% 10B. Resolve circular wall collisions

        rr2 = x.^2+y.^2;

        out = find(rr2 > Re^2);

        if ~isempty(out)

            d = sqrt(rr2(out));

            nx = x(out)./d;
            ny = y(out)./d;

            vn = vx(out).*nx+vy(out).*ny;

            movingOut = vn > 0;

            % Reflect outward-moving puck velocities.

            vx(out(movingOut)) = vx(out(movingOut)) ...
                -2*vn(movingOut).*nx(movingOut);

            vy(out(movingOut)) = vy(out(movingOut)) ...
                -2*vn(movingOut).*ny(movingOut);

            diagnostics.wallCollisionCount = ...
                diagnostics.wallCollisionCount+nnz(movingOut);

            % Project puck positions onto the effective boundary.
            yOld = y(out);

            x(out) = nx*Re;
            y(out) = ny*Re;

            % Preserve total mechanical energy after position correction.

            v2 = vx(out).^2+vy(out).^2;

            scale = sqrt( ...
                max(v2-2*g*(y(out)-yOld),0)./max(v2,eps));

            vx(out) = vx(out).*scale;
            vy(out) = vy(out).*scale;

        end

        %% 10C. Resolve elastic puck-puck collisions

        if N > 1

            [I,J] = find( ...
                ((x-x.').^2+(y-y.').^2 < twoR2) & pairMask);

            for q = 1:numel(I)

                i = I(q);
                j = J(q);

                dx = x(i)-x(j);
                dy = y(i)-y(j);

                d = hypot(dx,dy);

                if d == 0
                    continue;
                end

                nx = dx/d;
                ny = dy/d;

                vn = (vx(i)-vx(j))*nx ...
                    +(vy(i)-vy(j))*ny;

                if vn < 0

                    % Exchange normal components for equal masses.

                    vx(i) = vx(i)-vn*nx;
                    vy(i) = vy(i)-vn*ny;

                    vx(j) = vx(j)+vn*nx;
                    vy(j) = vy(j)+vn*ny;

                    diagnostics.pairCollisionCount = ...
                        diagnostics.pairCollisionCount+1;

                end

                % Symmetric positional overlap correction.

                overlap = (2*r-d)/2;

                x(i) = x(i)+overlap*nx;
                y(i) = y(i)+overlap*ny;

                x(j) = x(j)-overlap*nx;
                y(j) = y(j)-overlap*ny;

            end

        end

        %% 10D. Record synchronized puck states

        if mod(step,recEvery) == 0

            iR = iR+1;

            X(iR,:) = x.';
            Y(iR,:) = y.';

            VX(iR,:) = vx.';
            VY(iR,:) = vy.';

            E(iR) = 0.5*sum(vx.^2+vy.^2)+g*sum(y);

        end

    end

    %% 11. Package simulation histories

    S = struct();

    S.t = (0:nRec-1)'*recEvery*dt;

    S.X = X;
    S.Y = Y;

    S.VX = VX;
    S.VY = VY;

    S.Sp = hypot(VX,VY);

    S.E = E;

    S.nWall = diagnostics.wallCollisionCount;
    S.nPair = diagnostics.pairCollisionCount;

    S.cfg = c;

    %% 12. Final diagnostics

    diagnostics.recordCount = nRec;

    diagnostics.finalEnergy = E(end);

    diagnostics.initialEnergy = E(1);

    diagnostics.energyChange = E(end)-E(1);

    diagnostics.energyRelativeChange = ...
        diagnostics.energyChange/max(abs(E(1)),eps);

    fprintf('\nScenario C simulation complete.\n');

    fprintf('Wall collisions: %d\n', ...
        diagnostics.wallCollisionCount);

    fprintf('Puck-puck collision impulses: %d\n', ...
        diagnostics.pairCollisionCount);

    fprintf('Recorded states: %d\n',nRec);

end


%% ========================================================================
%  Local helper: generate randomized non-overlapping initial conditions
%  ========================================================================

function [x,y,vx,vy] = randomInitialState(c,Re)

    N = c.numPucks;

    r = c.puckRadius;

    x = zeros(N,1);
    y = zeros(N,1);

    stream = RandStream('mt19937ar','Seed',c.randomSeed);

    k = 0;
    tries = 0;

    %% Generate non-overlapping positions

    while k < N

        tries = tries+1;

        if tries > c.maxPlacementAttempts

            error('Could not place %d non-overlapping pucks.',N);

        end

        rho = Re*sqrt(rand(stream));

        angle = 2*pi*rand(stream);

        xn = rho*cos(angle);
        yn = rho*sin(angle);

        if k == 0 || all(hypot( ...
                x(1:k)-xn,y(1:k)-yn) > ...
                c.initialSpacingFactor*r)

            k = k+1;

            x(k) = xn;
            y(k) = yn;

        end

    end

    %% Assign random initial velocity directions

    angles = 2*pi*rand(stream,N,1);

    vx = c.initialSpeed*cos(angles);
    vy = c.initialSpeed*sin(angles);

end
