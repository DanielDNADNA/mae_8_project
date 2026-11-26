%% MAE 8 - Stage 4, Scenario C: Multiple pucks on a tilted podium
% Elastic collisions (walls + puck-puck), frictionless, identical pucks.
% All pucks start at the SAME speed in RANDOM directions. Downhill = -y.
clear; clc; close all;

%% ===================== PARAMETERS =====================
R        = 1.0;     % arena radius [m]
r        = 0.05;    % puck radius [m]  (r/R = size ratio)
N        = 40;      % number of pucks
v0       = 1.0;     % common initial speed [m/s]
thetaDeg = 5;       % podium tilt angle [deg]
gGrav    = 9.81;
g        = gGrav*sind(thetaDeg);   % effective downhill acceleration g*sin(theta)

T     = 300;        % simulated time [s]
dt    = 0.002;      % time step [s]
recDt = 0.05;       % recording interval [s]
tEq   = 100;       %%%%60% after this time the system is treated as equilibrated [s]
seed  = 1;

tAnim     = 100;     %%%%%60 animate first tAnim seconds
saveVideo = true;  % false before %%%true -> writes ScenarioC_animation.mp4

ratiosStudy = [0.01 0.03 0.05 0.08];   % r/R values for the size test
Tstudy      = 200;
tEqStudy    = 50;

%% ===================== MAIN SIMULATION =====================
P = struct('R',R,'r',r,'N',N,'v0',v0,'g',g,'T',T,'dt',dt,'recDt',recDt,'seed',seed);
fprintf('Running main simulation (N=%d, r/R=%.3f, theta=%g deg, g_eff=%.3f m/s^2)...\n',N,r/R,thetaDeg,g);
tic; S = runSim(P); fprintf('Done in %.1f s.\n',toc);
A  = analyzeRun(S,tEq);
Re = A.Re;
thC = linspace(0,2*pi,400);

fprintf('\n--- Equilibrium results (t >= %g s) ---\n',tEq);
fprintf('sigma^2 from kinetic energy  <v^2>/2         : %.4f m^2/s^2\n',A.sig2kin);
fprintf('sigma^2 theory (energy conservation)         : %.4f m^2/s^2\n',A.sig2th);

% common speed grid and Maxwell-Boltzmann curve
edgesV = linspace(0,4.5*sqrt(A.sig2th),31);
vv  = linspace(0,edgesV(end),300);
fMB = vv/A.sig2th.*exp(-vv.^2/(2*A.sig2th));      % 2D Maxwell-Boltzmann pdf

% density quantities (time-averaged, equilibrium)
yy = linspace(-Re,Re,2001)';
nb = 30; eY = linspace(-Re,Re,nb+1); yc = (eY(1:end-1)+eY(2:end))'/2; dY = eY(2)-eY(1);
cnt = histcounts(A.yLate,eY)';
wdt = 2*sqrt(Re^2-yc.^2);                          % chord width at each height
rhoSim = cnt/(sum(cnt)*dY)./wdt;                   % areal density, normalized to 1
Zth = trapz(yy,exp(-g*yy/A.sig2th).*2.*sqrt(Re^2-yy.^2));
rhoTh = exp(-g*yc/A.sig2th)/Zth;                   % theory: rho ~ exp(-g y / sigma^2)
valid = abs(yc)<0.9*Re & cnt>0;
pf = polyfit(yc(valid),log(rhoSim(valid)),1);
fprintf('sigma^2 from density slope (barometric fit)  : %.4f m^2/s^2\n',-g/pf(1));
fprintf('Bottom/top count ratio (|y|>Re/2): sim = %.2f, theory = %.2f\n', ...
    sum(A.yLate<-Re/2)/sum(A.yLate>Re/2), ratioBT(Re,g,A.sig2th));

% 2D density maps
nbH = 36; eH = linspace(-Re,Re,nbH+1); xcH = (eH(1:end-1)+eH(2:end))/2; dH = eH(2)-eH(1);
[XX,YY] = meshgrid(xcH,xcH);
maskOut = hypot(XX,YY) > Re - dH*0.75;
Hc = histcounts2(A.xLate,A.yLate,eH,eH)';
Hd = Hc; Hd(maskOut) = NaN; Hd = Hd/(sum(Hd(~maskOut))*dH^2);   % simulation
Ht = exp(-g*YY/A.sig2th); Ht(maskOut) = NaN; Ht = Ht/(sum(Ht(~maskOut))*dH^2); % theory
cLim = [0 max([Hd(:);Ht(:)],[],'omitnan')];

%% ===================== FIGURE 1: SPEED DISTRIBUTION vs TIME =====================
% Left: colour map, x = time, y = speed, colour = probability density of speed.
%       t=0: one bright line at v0 (all pucks same speed). It then spreads out.
% Right: KS distance to Maxwell-Boltzmann (smaller = closer to MB).
tShow = 20; dtW = 0.5;
tE = 0:dtW:tShow; nT = numel(tE)-1; tC = tE(1:end-1)+dtW/2;
vE = linspace(0,edgesV(end),41); vC = (vE(1:end-1)+vE(2:end))/2;
Mv = zeros(numel(vC),nT); Dks = zeros(nT,1);
for b = 1:nT
    rows = S.t>=tE(b) & S.t<tE(b+1);
    vb = reshape(S.Sp(rows,:),[],1);
    Mv(:,b) = histcounts(vb,vE,'Normalization','pdf')';
    Dks(b)  = ksMB(vb,A.sig2th);
end
figure('Color','w','Name','Figure 1 - Speed distribution vs time','Position',[60 80 1250 450]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile;
imagesc(tC,vC,Mv); set(gca,'YDir','normal'); colormap(gca,parula);
caxis([0 2*max(fMB)]); cb = colorbar; cb.Label.String = 'probability density of speed';
hold on; yline(sqrt(pi/2*A.sig2th),'w--','LineWidth',1.5);
text(tShow*0.55,sqrt(pi/2*A.sig2th)+0.07,'theory: equilibrium mean speed','Color','w');
xlabel('time t [s]'); ylabel('speed v [m/s]');
title('Fig. 1a  Speed distribution vs time (all start at v_0, then spread out)');
nexttile;
semilogy(tC,Dks,'o-','LineWidth',1.2); hold on;
yline(1.36/sqrt(dtW/recDt*N),'k--','noise floor (statistical)'); grid on;
xlabel('time t [s]'); ylabel('KS distance to Maxwell-Boltzmann');
title('Fig. 1b  How close to Maxwell-Boltzmann (lower = closer)');

%% ===================== FIGURE 2: DISTRIBUTION THE SPEED SETTLES INTO (several times) =====================
tList = [0 0.5 1 2 4 8 16]; winLen = 0.5;
figure('Color','w','Name','Figure 2 - Speed histograms at different times','Position',[60 60 1350 620]);
tl2 = tiledlayout(2,4,'TileSpacing','compact');
title(tl2,'Fig. 2  Speed histogram (blue) at different times vs equilibrium Maxwell-Boltzmann (red)');
for k = 1:numel(tList)+1
    nexttile;
    if k <= numel(tList)
        rows = S.t>=tList(k) & S.t<tList(k)+winLen; lbl = sprintf('t = %.1f s',tList(k));
    else
        rows = S.t>=tEq; lbl = sprintf('t \\geq %g s (equilibrium)',tEq);
    end
    vk = reshape(S.Sp(rows,:),[],1);
    histogram(vk,'BinEdges',edgesV,'Normalization','pdf','FaceColor',[.3 .6 .9]); hold on;
    plot(vv,fMB,'r','LineWidth',1.5);
    ylim([0 1.8*max(fMB)]); xlim([0 edgesV(end)]);
    title(sprintf('%s,  KS=%.3f',lbl,ksMB(vk,A.sig2th))); xlabel('speed v [m/s]'); ylabel('pdf');
    if k==1, legend('simulation','Maxwell-Boltzmann'); end
end

%% ===================== FIGURE 3: LONG-TERM AVERAGE DENSITY vs POSITION (simulation) =====================
figure('Color','w','Name','Figure 3 - Long-term density vs position','Position',[60 80 1200 470]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile;
imagesc(xcH,xcH,Hd); set(gca,'YDir','normal'); axis equal tight; hold on;
colormap(gca,hot); colorbar; caxis(cLim);
plot(R*cos(thC),R*sin(thC),'c','LineWidth',1.5);
xlabel('x [m]'); ylabel('y [m]   (bottom = downhill, top = uphill)');
title('Fig. 3a  Time-averaged puck density map (bright = pucks often here)');
nexttile;
plot(yc(valid),rhoSim(valid),'bo-','MarkerFaceColor','b','LineWidth',1.2); grid on;
xlabel('position y [m]    (left = downhill,  right = uphill)'); ylabel('areal density (pucks per area, normalized)');
title('Fig. 3b  Density vs position along the slope');

%% ===================== FIGURE 4: SIMULATION vs THEORY (speed AND density) =====================
figure('Color','w','Name','Figure 4 - Simulation vs theory','Position',[50 40 1250 800]);
tl4 = tiledlayout(2,2,'TileSpacing','compact');
title(tl4,'Fig. 4  Simulation vs theory (equilibrium, t \geq tEq)');
nexttile;   % (a) speed vs MB
histogram(A.vLate,'BinEdges',edgesV,'Normalization','pdf','FaceColor',[.3 .6 .9]); hold on;
plot(vv,fMB,'r','LineWidth',2);
xlabel('speed v [m/s]'); ylabel('pdf'); grid on;
legend('simulation','2D Maxwell-Boltzmann  f=(v/\sigma^2)e^{-v^2/2\sigma^2}');
title(sprintf('4a  Speed distribution vs theory  (KS=%.3f)',ksMB(A.vLate,A.sig2th)));
nexttile;   % (b) density vs height, semilog
semilogy(yc(valid),rhoSim(valid),'bo','MarkerFaceColor','b'); hold on;
semilogy(yc,rhoTh,'r','LineWidth',2);
semilogy(yc,exp(polyval(pf,yc)),'k--');
xlabel('position y [m]   (left = downhill, right = uphill)'); ylabel('areal density');
legend('simulation','theory \rho\propto e^{-g y/\sigma^2}','straight-line fit','Location','northeast'); grid on;
title('4b  Density vs height vs theory (straight line on log axis)');
nexttile;   % (c) theory heat map
imagesc(xcH,xcH,Ht); set(gca,'YDir','normal'); axis equal tight; hold on;
colormap(gca,hot); colorbar; caxis(cLim);
plot(R*cos(thC),R*sin(thC),'c','LineWidth',1.5);
xlabel('x [m]'); ylabel('y [m]'); title('4c  Theory density map (compare with Fig. 3a)');
nexttile;   % (d) marginal height pdf
histogram(A.yLate,'BinEdges',eY,'Normalization','pdf','FaceColor',[.3 .6 .9]); hold on;
plot(yy,pThFun(yy,Re,g,A.sig2th),'r','LineWidth',2);
xlabel('position y [m]   (left = downhill, right = uphill)'); ylabel('pdf of height'); grid on;
legend('simulation','theory','Location','north'); title('4d  Height distribution vs theory');

%% ===================== ANIMATION =====================
nA = find(S.t<=tAnim,1,'last'); nPh = 24;
ph = linspace(0,2*pi,nPh+1)'; ph(end) = [];
Faces = reshape(1:N*nPh,nPh,N)';
nWin = max(1,round(1/recDt)); ctr = (edgesV(1:end-1)+edgesV(2:end))/2;
KE = mean(S.Sp.^2,2)/2; vmaxC = 3*sqrt(A.sig2th);

fig = figure('Color','w','Name','Animation','Position',[60 60 1250 620]);
tl = tiledlayout(2,2,'TileSpacing','compact');
ax1 = nexttile(1,[2 1]); hold(ax1,'on'); axis(ax1,'equal');
plot(ax1,R*cos(thC),R*sin(thC),'k','LineWidth',2);
xlim(ax1,[-1.35 1.35]*R); ylim(ax1,[-1.25 1.25]*R);
quiver(ax1,-1.2*R,0.4*R,0,-0.6*R,0,'Color',[.8 0 0],'LineWidth',2,'MaxHeadSize',1);
text(ax1,-1.33*R,0.02*R,'downhill','Color',[.8 0 0],'Rotation',90);
Vx = S.X(1,:)+r*cos(ph); Vy = S.Y(1,:)+r*sin(ph);
hP = patch(ax1,'Faces',Faces,'Vertices',[Vx(:) Vy(:)],'FaceVertexCData',S.Sp(1,:)', ...
    'FaceColor','flat','EdgeColor','k');
colormap(ax1,parula); caxis(ax1,[0 vmaxC]); cb = colorbar(ax1); cb.Label.String = 'speed [m/s]';
xlabel(ax1,'x [m]'); ylabel(ax1,'y [m]'); title(ax1,'Pucks on tilted podium');
ax2 = nexttile(2); hold(ax2,'on');
hb = bar(ax2,ctr,zeros(size(ctr)),1,'FaceColor',[.3 .6 .9]);
plot(ax2,vv,fMB,'r','LineWidth',1.5);
xlim(ax2,[0 edgesV(end)]); ylim(ax2,[0 1.8*max(fMB)]);
xlabel(ax2,'speed [m/s]'); ylabel(ax2,'pdf'); title(ax2,'Speed distribution (last 1 s) vs Maxwell-Boltzmann');
legend(ax2,'simulation','theory');
ax3 = nexttile(4); hold(ax3,'on'); grid(ax3,'on');
yline(ax3,A.sig2th,'r--','theory equilibrium');
hKE = plot(ax3,nan,nan,'b','LineWidth',1.5);
xlim(ax3,[0 S.t(nA)]); ylim(ax3,[0 1.3*max(KE(1:nA))]);
xlabel(ax3,'t [s]'); ylabel(ax3,'<v^2>/2'); title(ax3,'Mean kinetic energy per puck');
if saveVideo, vw = VideoWriter('ScenarioC_animation.mp4','MPEG-4'); vw.FrameRate = 20; open(vw); end
for k = 1:nA
        if ~isvalid(fig), break; end
    Vx = S.X(k,:)+r*cos(ph); Vy = S.Y(k,:)+r*sin(ph);
    set(hP,'Vertices',[Vx(:) Vy(:)],'FaceVertexCData',S.Sp(k,:)');
    rows = max(1,k-nWin+1):k;
    set(hb,'YData',histcounts(reshape(S.Sp(rows,:),[],1),edgesV,'Normalization','pdf'));
    set(hKE,'XData',S.t(1:k),'YData',KE(1:k));
    title(tl,sprintf('Scenario C animation:  t = %.2f s',S.t(k)));
    drawnow limitrate;
    if saveVideo, writeVideo(vw,getframe(fig)); end
end
if saveVideo, close(vw); end

%% ===================== FIGURE 5: EFFECT OF PUCK SIZE (r/R) =====================
nS = numel(ratiosStudy); cols = lines(nS);
res = zeros(nS,9); resS = cell(nS,1);
for k = 1:nS
    Pk = P; Pk.r = ratiosStudy(k)*R; Pk.T = Tstudy; Pk.seed = 100+k;
    fprintf('Size study %d/%d: r/R = %.3f ...\n',k,nS,ratiosStudy(k));
    Sk = runSim(Pk); Ak = analyzeRun(Sk,tEqStudy); resS{k} = Ak;
    phi = N*Pk.r^2/R^2;
    res(k,:) = [ratiosStudy(k), phi, Ak.sig2kin, Ak.sig2th, ksMB(Ak.vLate,Ak.sig2kin), ...
        mean(Ak.yLate), meanYth(Ak.Re,g,Ak.sig2th), ...
        sum(Ak.yLate<-Ak.Re/2)/sum(Ak.yLate>Ak.Re/2), ratioBT(Ak.Re,g,Ak.sig2th)];
end
tbl = array2table(res,'VariableNames',{'r_over_R','area_fraction','sig2_kin','sig2_theory', ...
    'KS_vs_MB','y_mean_sim','y_mean_theory','bottom_top_sim','bottom_top_theory'});
disp(tbl);

figure('Color','w','Name','Figure 5 - Effect of puck size','Position',[40 60 1350 440]);
tl5 = tiledlayout(1,3,'TileSpacing','compact');
title(tl5,'Fig. 5  Effect of puck size relative to arena size (r/R)');
nexttile; hold on;
uu = linspace(0,4.5,200); plot(uu,uu.*exp(-uu.^2/2),'k','LineWidth',2);
for k = 1:nS
    Ak = resS{k};
    histogram(Ak.vLate/sqrt(Ak.sig2kin),'BinEdges',linspace(0,4.5,31),'Normalization','pdf', ...
        'DisplayStyle','stairs','EdgeColor',cols(k,:),'LineWidth',1.3);
end
xlabel('scaled speed v/\sigma'); ylabel('pdf'); grid on;
legend([{'Maxwell-Boltzmann'},arrayfun(@(x) sprintf('r/R=%.2f',x),ratiosStudy,'UniformOutput',false)]);
title('5a  Speed distribution (stays Maxwell-Boltzmann for all sizes?)');
nexttile; hold on;
for k = 1:nS
    Ak = resS{k}; eK = linspace(-Ak.Re,Ak.Re,26);
    histogram(Ak.yLate,'BinEdges',eK,'Normalization','pdf','DisplayStyle','stairs','EdgeColor',cols(k,:),'LineWidth',1.5);
    yk = linspace(-Ak.Re,Ak.Re,400)';
    plot(yk,pThFun(yk,Ak.Re,g,Ak.sig2th),'--','Color',cols(k,:));
end
xlabel('position y [m]  (left = downhill)'); ylabel('pdf'); grid on;
title('5b  Height distribution (solid: sim, dashed: point-puck theory)');
nexttile; hold on;
plot(res(:,1),res(:,8),'bo-','LineWidth',1.5,'MarkerFaceColor','b');
plot(res(:,1),res(:,9),'rs--','LineWidth',1.5,'MarkerFaceColor','r');
xlabel('r/R'); ylabel('count ratio  (downhill / uphill)'); grid on;
legend('simulation','point-puck theory'); title('5c  Downhill/uphill contrast vs puck size');

%% ===================== FIGURE 6: HOW PUCK SIZE AFFECTS THE DISTRIBUTIONS (quantitative) =====================
% Uses the size-study runs from Figure 5 (resS, res). Compares simulation with point-puck theory
% as a function of r/R and area fraction phi = N r^2/R^2.
sig2fit = zeros(nS,1); rmsErr = zeros(nS,1); noiseKS = zeros(nS,1);
for k = 1:nS
    Ak  = resS{k};
    eK  = linspace(-Ak.Re,Ak.Re,21); ycK = ((eK(1:end-1)+eK(2:end))/2)'; dK = eK(2)-eK(1);
    cK  = histcounts(Ak.yLate,eK)';
    wK  = 2*sqrt(Ak.Re^2-ycK.^2);
    rhoK = cK/(sum(cK)*dK)./wK;                       % simulated areal density vs height
    okK = abs(ycK)<0.9*Ak.Re & cK>0;
    pK  = polyfit(ycK(okK),log(rhoK(okK)),1);
    sig2fit(k) = -g/pK(1);                            % sigma^2 implied by density slope
    pSim = cK/(sum(cK)*dK); pTh = pThFun(ycK,Ak.Re,g,Ak.sig2th);
    rmsErr(k) = sqrt(mean((pSim-pTh).^2))/max(pTh);   % relative RMS error of height pdf
    noiseKS(k) = 1.36/sqrt(numel(Ak.vLate));          % approx. statistical KS floor
end
tbl6 = table(res(:,1),res(:,2),res(:,3),res(:,4),sig2fit,res(:,5),rmsErr, ...
    'VariableNames',{'r_over_R','area_fraction','sig2_kinetic','sig2_theory','sig2_from_density','KS_speed','height_pdf_rms_err'});
disp(tbl6);

xl = arrayfun(@(a,b) sprintf('%.2f\n(\\phi=%.2f)',a,b),res(:,1),res(:,2),'UniformOutput',false);
figure('Color','w','Name','Figure 6 - Puck size effect (quantitative)','Position',[50 40 1250 780]);
tl6 = tiledlayout(2,2,'TileSpacing','compact');
title(tl6,'Fig. 6  How puck size (r/R) changes the distributions;  \phi = area fraction occupied by pucks');

nexttile; hold on;
plot(res(:,1),res(:,5),'bo-','LineWidth',1.5,'MarkerFaceColor','b');
plot(res(:,1),noiseKS,'k--','LineWidth',1.2);
xticks(res(:,1)); xticklabels(xl); grid on;
xlabel('r/R'); ylabel('KS distance to Maxwell-Boltzmann');
legend('simulation','statistical noise floor (approx.)','Location','best');
title('6a  Speed distribution vs MB (lower = closer)');

nexttile; hold on;
plot(res(:,1),res(:,4),'rs--','LineWidth',1.5,'MarkerFaceColor','r');
plot(res(:,1),res(:,3),'bo-','LineWidth',1.5,'MarkerFaceColor','b');
plot(res(:,1),sig2fit,'g^-','LineWidth',1.5,'MarkerFaceColor','g');
xticks(res(:,1)); xticklabels(xl); grid on;
xlabel('r/R'); ylabel('\sigma^2  [m^2/s^2]');
legend('theory (energy conservation)','from kinetic energy','from density slope','Location','best');
title('6b  Three independent estimates of \sigma^2 (should agree)');

nexttile; hold on;
plot(res(:,1),res(:,6)./(1-res(:,1)),'bo-','LineWidth',1.5,'MarkerFaceColor','b');
plot(res(:,1),res(:,7)./(1-res(:,1)),'rs--','LineWidth',1.5,'MarkerFaceColor','r');
yline(0,'k:');
xticks(res(:,1)); xticklabels(xl); grid on;
xlabel('r/R'); ylabel('mean height <y> / R   (negative = downhill)');
legend('simulation','point-puck theory','Location','best');
title('6c  Average position: how far downhill the pucks sit');

nexttile; hold on;
plot(res(:,1),rmsErr,'mo-','LineWidth',1.5,'MarkerFaceColor','m');
xticks(res(:,1)); xticklabels(xl); grid on;
xlabel('r/R'); ylabel('relative RMS error of height pdf');
title('6d  Density disagreement with theory (higher = worse)');
%% ===================== SUPPLEMENTARY CHECK: ENERGY CONSERVATION =====================
figure('Color','w','Name','Check - Energy conservation');
plot(S.t,(S.E-S.E(1))/S.E(1),'k'); grid on;
xlabel('t [s]'); ylabel('(E-E_0)/E_0');
title('Verification: total energy (KE+PE) drift should stay near zero');

%% ===================== SAVE ALL FIGURES =====================
outDir = 'ScenarioC_figures';
if ~exist(outDir,'dir'), mkdir(outDir); end
figs = findall(groot,'Type','figure');
[~,ord] = sort([figs.Number]); figs = figs(ord);      % 按图号顺序
pdfFile = fullfile(outDir,'ScenarioC_all_figures.pdf');
if exist(pdfFile,'file'), delete(pdfFile); end
for i = 1:numel(figs)
    f = figs(i);
    if strcmp(f.Name,'Animation'), continue; end      % 动画窗口不存成静态图
    nm = regexprep(f.Name,'[^\w\-]+','_');
    exportgraphics(f,fullfile(outDir,sprintf('%02d_%s.png',f.Number,nm)),'Resolution',200);
    exportgraphics(f,pdfFile,'Append',true);          % 每张图一页，合并到同一个 PDF
end
fprintf('All figures saved in folder: %s\n',fullfile(pwd,outDir));
%% ===================== LOCAL FUNCTIONS =====================
function S = runSim(P)
    rng(P.seed);
    N = P.N; r = P.r; Re = P.R - r; dt = P.dt; g = P.g; ay = -g;
    x = zeros(N,1); y = zeros(N,1); k = 0;
    while k < N
        rho = Re*sqrt(rand); a = 2*pi*rand; xn = rho*cos(a); yn = rho*sin(a);
        if k==0 || all(hypot(x(1:k)-xn,y(1:k)-yn) > 2.05*r)
            k = k+1; x(k) = xn; y(k) = yn;
        end
    end
    ang = 2*pi*rand(N,1); vx = P.v0*cos(ang); vy = P.v0*sin(ang);
    nSteps = round(P.T/dt); recEvery = round(P.recDt/dt); nRec = floor(nSteps/recEvery)+1;
    X = zeros(nRec,N); Y = X; Sp = X; E = zeros(nRec,1);
    iR = 1; X(1,:) = x'; Y(1,:) = y'; Sp(1,:) = hypot(vx,vy)'; E(1) = 0.5*sum(vx.^2+vy.^2)+g*sum(y);
    U = triu(true(N),1); twoR2 = (2*r)^2; nColl = 0;
    for step = 1:nSteps
        x = x + vx*dt;  y = y + vy*dt + 0.5*ay*dt^2;  vy = vy + ay*dt;
        rr2 = x.^2 + y.^2; out = find(rr2 > Re^2);
        if ~isempty(out)
            d = sqrt(rr2(out)); nx = x(out)./d; ny = y(out)./d;
            vn = vx(out).*nx + vy(out).*ny; m = vn > 0;
            vx(out(m)) = vx(out(m)) - 2*vn(m).*nx(m);
            vy(out(m)) = vy(out(m)) - 2*vn(m).*ny(m);
            x(out) = nx*Re; y(out) = ny*Re;
        end
        dx = x - x.'; dy = y - y.';
        [I,J] = find((dx.^2+dy.^2 < twoR2) & U);
        for q = 1:numel(I)
            i = I(q); j = J(q);
            ddx = x(i)-x(j); ddy = y(i)-y(j); d = hypot(ddx,ddy); nx = ddx/d; ny = ddy/d;
            vn = (vx(i)-vx(j))*nx + (vy(i)-vy(j))*ny;
            if vn < 0
                vx(i) = vx(i)-vn*nx; vy(i) = vy(i)-vn*ny;
                vx(j) = vx(j)+vn*nx; vy(j) = vy(j)+vn*ny; nColl = nColl+1;
            end
            ov = (2*r-d)/2;
            x(i) = x(i)+ov*nx; y(i) = y(i)+ov*ny; x(j) = x(j)-ov*nx; y(j) = y(j)-ov*ny;
        end
        if mod(step,recEvery) == 0
            iR = iR+1; X(iR,:) = x'; Y(iR,:) = y'; Sp(iR,:) = hypot(vx,vy)';
            E(iR) = 0.5*sum(vx.^2+vy.^2) + g*sum(y);
        end
    end
    S = struct('P',P,'t',(0:nRec-1)'*recEvery*dt,'X',X,'Y',Y,'Sp',Sp,'E',E,'nColl',nColl);
end

function A = analyzeRun(S,tEq)
    P = S.P; late = S.t >= tEq;
    A.Re = P.R - P.r;
    A.vLate = reshape(S.Sp(late,:),[],1);
    A.xLate = reshape(S.X(late,:),[],1);
    A.yLate = reshape(S.Y(late,:),[],1);
    A.sig2kin = mean(A.vLate.^2)/2;
    A.Eper = S.E(1)/P.N;
    A.sig2th = fzero(@(s2) s2 + P.g*meanYth(A.Re,P.g,s2) - A.Eper, [1e-3 1e3]);
end

function my = meanYth(Re,g,s2)
    u = linspace(-1,1,4001)'; q = sqrt(max(1-u.^2,0)).*exp(-(g*Re/s2)*(u+1));
    my = Re*trapz(u,u.*q)/trapz(u,q);
end

function p = pThFun(y,Re,g,s2)
    yy = linspace(-Re,Re,4001)';
    Z = trapz(yy,sqrt(Re^2-yy.^2).*exp(-g*(yy+Re)/s2));
    p = sqrt(max(Re^2-y.^2,0)).*exp(-g*(y+Re)/s2)/Z;
end

function rt = ratioBT(Re,g,s2)
    yy = linspace(-Re,Re,4001)'; q = sqrt(max(Re^2-yy.^2,0)).*exp(-g*(yy+Re)/s2);
    rt = trapz(yy(yy<=-Re/2),q(yy<=-Re/2))/trapz(yy(yy>=Re/2),q(yy>=Re/2));
end

function D = ksMB(v,s2)
    v = sort(v(:)); n = numel(v); F = 1-exp(-v.^2/(2*s2));
    D = max(max((1:n)'/n-F), max(F-(0:n-1)'/n));
end