function mppt_hybrid()
% ======================================================================
%  HYBRID MPPT  =  Machine Learning (regression)  +  Perturb & Observe
%  Compared against conventional P&O
%
%  Idea:
%   1) ML model (quadratic regression, trained offline) predicts the
%      voltage of the Maximum Power Point (Vmpp) from irradiance G and
%      temperature T  -> fast, coarse jump close to the MPP.
%   2) P&O with a SMALL step then fine-tunes around that point
%      -> accurate, low steady-state oscillation.
%
%  Run:  >> mppt_hybrid        (no toolboxes needed)
% ======================================================================
clc; close all;

%% ---------------- PV module parameters (single-diode, simplified) -----
pv.Ns = 54;  pv.n = 1.3;  pv.k = 1.381e-23;  pv.q = 1.602e-19;
pv.Isc = 8.21;  pv.Voc25 = 32.9;  pv.alpha = 0.0032;  pv.beta = -0.123;
pv.Vmax = 40;

%% ---------------- Simulation settings ---------------------------------
Ts     = 0.01;                  % MPPT sampling time [s]
segLen = 500;                   % samples per condition (5 s)
Gseg   = [1000  600  800  400]; % irradiance  [W/m^2]
Tseg   = [  25   35   45   30]; % temperature [degC]
N      = segLen*numel(Gseg);
t      = (0:N-1)*Ts;
G      = repelem(Gseg, segLen);
T      = repelem(Tseg, segLen);
V0     = 5;                     % start voltage [V]

stepPO = 0.20;                  % P&O step  (conventional)   [V]
stepH  = 0.05;                  % P&O step  (inside hybrid)  [V]
band   = 1.5;                   % ML re-jump threshold       [V]

%% ---------------- True MPP (reference) --------------------------------
Pmpp = zeros(1,N);
for s = 1:numel(Gseg)
    [Pm,~] = trueMPP(Gseg(s), Tseg(s), pv);
    Pmpp((s-1)*segLen+1 : s*segLen) = Pm;
end

%% ---------------- Train ML model (offline) ----------------------------
[Gtr,Ttr] = meshgrid(100:50:1000, 15:5:65);
Gtr = Gtr(:);  Ttr = Ttr(:);
Vtr = zeros(size(Gtr));
for i = 1:numel(Gtr)
    [~,Vtr(i)] = trueMPP(Gtr(i), Ttr(i), pv);
end
w = features(Gtr,Ttr) \ Vtr;                 % least-squares regression
predVmpp = @(g,tt) features(g,tt)*w;
fprintf('ML model trained: RMSE of Vmpp = %.3f V\n\n', ...
        sqrt(mean((features(Gtr,Ttr)*w - Vtr).^2)));

%% ---------------- Run both algorithms ---------------------------------
[V_po, P_po] = runMPPT(false, G,T,N,V0,stepPO,band,predVmpp,pv);
[V_hy, P_hy] = runMPPT(true , G,T,N,V0,stepH ,band,predVmpp,pv);

%% ---------------- Performance metrics ---------------------------------
M_po = metrics(P_po, Pmpp, Ts, segLen, numel(Gseg));
M_hy = metrics(P_hy, Pmpp, Ts, segLen, numel(Gseg));

Metric = {'MPPT efficiency [%]'; 'Energy harvested [J]'; ...
          'Avg settling time [s]'; 'Steady-state power ripple [W]'};
PandO  = round([M_po.eff; M_po.E; M_po.settle; M_po.ripple], 3);
Hybrid = round([M_hy.eff; M_hy.E; M_hy.settle; M_hy.ripple], 3);
Change = round(Hybrid - PandO, 3);

Tbl = table(Metric, PandO, Hybrid, Change);
disp('================ PERFORMANCE COMPARISON ================');
disp(Tbl);
writetable(Tbl, 'mppt_comparison_table.csv');
disp('Table saved to mppt_comparison_table.csv');

%% ---------------- Plots ------------------------------------------------
figure('Name','MPPT: P&O vs Hybrid','Position',[80 60 1100 750]);

subplot(2,2,1);
yyaxis left;  plot(t,G,'b','LineWidth',1.5); ylabel('G [W/m^2]');
yyaxis right; plot(t,T,'r','LineWidth',1.5); ylabel('T [\circC]');
xlabel('Time [s]'); title('Operating condition'); grid on;

subplot(2,2,2);
plot(t,Pmpp,'k--','LineWidth',1.2); hold on;
plot(t,P_po,'r','LineWidth',1.2);
xlabel('Time [s]'); ylabel('Power [W]'); grid on;
title('MPPT using only P&O'); legend('True P_{mpp}','P&O','Location','south');

subplot(2,2,3);
plot(t,Pmpp,'k--','LineWidth',1.2); hold on;
plot(t,P_hy,'Color',[0 0.6 0],'LineWidth',1.2);
xlabel('Time [s]'); ylabel('Power [W]'); grid on;
title('MPPT using Hybrid (ML + P&O)'); legend('True P_{mpp}','Hybrid','Location','south');

subplot(2,2,4);
idx = t <= 2.5;
plot(t(idx),Pmpp(idx),'k--','LineWidth',1.2); hold on;
plot(t(idx),P_po(idx),'r','LineWidth',1.5);
plot(t(idx),P_hy(idx),'Color',[0 0.6 0],'LineWidth',1.5);
xlabel('Time [s]'); ylabel('Power [W]'); grid on;
title('Zoom: start-up tracking (0-2.5 s)');
legend('True P_{mpp}','P&O','Hybrid','Location','southeast');
end

%% ======================================================================
%                          LOCAL FUNCTIONS
%% ======================================================================
function [P,I] = pvModel(V,G,T,pv)
% Simplified single-diode PV module (Rs, Rsh neglected)
Tk  = T + 273.15;
a   = pv.Ns*pv.n*pv.k*Tk/pv.q;
IscT = pv.Isc*(1+pv.alpha*(T-25));
VocT = pv.Voc25 + pv.beta*(T-25);
I0  = IscT ./ (exp(VocT./a) - 1);
Iph = IscT .* G/1000;
V   = min(max(V,0), pv.Vmax);
I   = max(Iph - I0.*(exp(V./a)-1), 0);
P   = V.*I;
end

function [Pm,Vm] = trueMPP(G,T,pv)
Vs = 0:0.02:pv.Vmax;
P  = pvModel(Vs,G,T,pv);
[Pm,i] = max(P);
Vm = Vs(i);
end

function X = features(G,T)
% Quadratic regression features in ln(G) and T
g = log(max(G(:),1)/1000);  tt = (T(:)-25)/25;
X = [ones(size(g)), g, tt, g.^2, tt.^2, g.*tt];
end

function [V,P] = runMPPT(isHybrid,G,T,N,V0,step,band,predVmpp,pv)
V = zeros(1,N);  P = zeros(1,N);  V(1) = V0;
for k = 1:N
    P(k) = pvModel(V(k),G(k),T(k),pv);
    if k == N, break; end

    % ---- ML stage (hybrid only): jump if far from predicted Vmpp
    if isHybrid
        Vml = predVmpp(G(k),T(k));
        if abs(V(k)-Vml) > band
            V(k+1) = Vml;
            continue;
        end
    end

    % ---- P&O stage
    if k == 1
        V(k+1) = V(k) + step;
    else
        dP = P(k)-P(k-1);  dV = V(k)-V(k-1);
        if dP*dV > 0
            V(k+1) = V(k) + step;
        elseif dP*dV < 0
            V(k+1) = V(k) - step;
        else
            V(k+1) = V(k) + step;
        end
    end
    V(k+1) = min(max(V(k+1), 1), pv.Vmax);
end
end

function M = metrics(P,Pmpp,Ts,segLen,nSeg)
M.eff = 100*sum(P)/sum(Pmpp);
M.E   = sum(P)*Ts;
st = zeros(1,nSeg);  rp = zeros(1,nSeg);
for s = 1:nSeg
    r  = (s-1)*segLen+1 : s*segLen;
    Ps = P(r);  Pm = Pmpp(r(1));
    last = find(Ps < 0.98*Pm, 1, 'last');       % last time outside 2 % band
    if isempty(last), st(s) = 0; else, st(s) = last*Ts; end
    tail  = Ps(end-99:end);                      % last 1 s of the segment
    rp(s) = max(tail) - min(tail);
end
M.settle = mean(st);
M.ripple = mean(rp);
end
