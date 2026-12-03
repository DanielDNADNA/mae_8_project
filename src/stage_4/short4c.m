%% MAE 8 - Stage 4, Scenario C: PURE EXPERIMENT (simulation only: no theory, no checks, no figures)
% Pucks on a tilted podium. Frictionless, all collisions elastic (walls + pucks).
% All pucks start at the same speed in random directions. Downhill = -y.
% Output: ScenarioC_data.mat  (S = main run, Sstudy = runs with different puck sizes)
clear; clc;

%% PARAMETERS
R        = 1.0;               % arena radius [m]
r        = 0.05;              % puck radius [m]
N        = 40;                % number of pucks
v0       = 1.0;               % initial speed of every puck [m/s]
thetaDeg = 5;                 % tilt angle [deg]
g        = 9.81*sind(thetaDeg);   % effective downhill acceleration
T        = 300;               % simulated time [s]
dt       = 0.002;             % time step [s]
recDt    = 0.05;              % recording interval [s]
seed     = 1;

ratiosStudy = [0.01 0.03 0.05 0.08];   % r/R values for the puck-size experiment
Tstudy      = 200;                     % run time for each size [s]

%% MAIN RUN
P = struct('R',R,'r',r,'N',N,'v0',v0,'g',g,'T',T,'dt',dt,'recDt',recDt,'seed',seed);
fprintf('Main run (N=%d, r/R=%.3f)...\n',N,r/R);
S = runSim(P);

%% PUCK-SIZE EXPERIMENT
Sstudy = cell(numel(ratiosStudy),1);
for k = 1:numel(ratiosStudy)
    Pk = P; Pk.r = ratiosStudy(k)*R; Pk.T = Tstudy; Pk.seed = 100+k;
    fprintf('Size run %d/%d: r/R = %.3f ...\n',k,numel(ratiosStudy),ratiosStudy(k));
    Sstudy{k} = runSim(Pk);
end

save('ScenarioC_data.mat','S','Sstudy','P','ratiosStudy');
fprintf('Done. Data saved in ScenarioC_data.mat\n');

%% SIMULATION FUNCTION
function S = runSim(P)
% Output S: t (record times), X, Y (positions), Sp (speeds); one row per record, one column per puck.
rng(P.seed);
N = P.N; r = P.r; Re = P.R - r; dt = P.dt; g = P.g;
x = zeros(N,1); y = zeros(N,1); k = 0;
while k < N                                       % random non-overlapping start
    rho = Re*sqrt(rand); a = 2*pi*rand; xn = rho*cos(a); yn = rho*sin(a);
    if k==0 || all(hypot(x(1:k)-xn,y(1:k)-yn) > 2.05*r)
        k = k+1; x(k) = xn; y(k) = yn;
    end
end
ang = 2*pi*rand(N,1); vx = P.v0*cos(ang); vy = P.v0*sin(ang);   % same speed, random direction
nSteps = round(P.T/dt); every = round(P.recDt/dt); nRec = floor(nSteps/every)+1;
X = zeros(nRec,N); Y = X; Sp = X; iR = 1;
X(1,:) = x'; Y(1,:) = y'; Sp(1,:) = hypot(vx,vy)';
U = triu(true(N),1);
for step = 1:nSteps
    x = x + vx*dt;  y = y + vy*dt - 0.5*g*dt^2;  vy = vy - g*dt;   % motion with downhill gravity
    d2 = x.^2 + y.^2; out = find(d2 > Re^2);                        % wall collision: reflect
    if ~isempty(out)
        d = sqrt(d2(out)); nx = x(out)./d; ny = y(out)./d;
        vn = vx(out).*nx + vy(out).*ny; m = vn > 0;
        vx(out(m)) = vx(out(m)) - 2*vn(m).*nx(m);
        vy(out(m)) = vy(out(m)) - 2*vn(m).*ny(m);
        x(out) = nx*Re; y(out) = ny*Re;
    end
    [I,J] = find(((x-x.').^2 + (y-y.').^2 < (2*r)^2) & U);         % puck-puck collision
    for q = 1:numel(I)
        i = I(q); j = J(q); dx = x(i)-x(j); dy = y(i)-y(j); d = hypot(dx,dy); nx = dx/d; ny = dy/d;
        vn = (vx(i)-vx(j))*nx + (vy(i)-vy(j))*ny;
        if vn < 0                                                    % equal masses: swap normal components
            vx(i) = vx(i)-vn*nx; vy(i) = vy(i)-vn*ny;
            vx(j) = vx(j)+vn*nx; vy(j) = vy(j)+vn*ny;
        end
        ov = (2*r-d)/2; x(i) = x(i)+ov*nx; y(i) = y(i)+ov*ny; x(j) = x(j)-ov*nx; y(j) = y(j)-ov*ny;
    end
    if mod(step,every) == 0
        iR = iR+1; X(iR,:) = x'; Y(iR,:) = y'; Sp(iR,:) = hypot(vx,vy)';
    end
end
S = struct('t',(0:nRec-1)'*every*dt,'X',X,'Y',Y,'Sp',Sp);
end