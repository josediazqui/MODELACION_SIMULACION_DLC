
%% ===============================================================================
%  SECCIÓN 7: Modelo Control Predictivo MPC de sistema DLC monofásico
%  Requiere: Control System Toolbox y Model Predictive Control Toolbox
%  Coherente con parámetros físicos de Sección 5 y diseño de Sección 7
% ================================================================================
clear; clc; close all;

%% 1. Parámetros físicos y punto de operación nominal (Sección 5)
p.rho_w  = 994.0;      % kg/m^3
p.cp_w   = 4178.0;     % J/(kg*K)
p.C_j    = 15.0;       % J/K
p.C_cp   = 135.0;      % J/K
p.C_w    = 103.8;      % J/K
p.R_tim  = 0.05;       % K/W
p.UA_0   = 25.0;       % W/K
p.n      = 0.60;       % Exponente Nusselt-Reynolds
p.Q_0    = 350.0;      % W
p.Twin_0 = 30.0;       % degC
p.m_0    = 0.012;      % kg/s
p.m_min  = 0.004;      % kg/s
p.m_max  = 0.025;      % kg/s
p.tau_p  = 1.5;        % s
p.du_max = 0.005;      % kg/s^2
p.P_0    = 4.0;        % W
p.V_tub  = 6.03e-5;    % m^3
p.Tj_max = 85.0;       % degC
Ts       = 0.5;        % s

% Punto de operacion nominal (Ec. 14)
Tw_0  = p.Twin_0 + p.Q_0 / (p.m_0 * p.cp_w);
Tcp_0 = Tw_0 + p.Q_0 / p.UA_0;
Tj_0  = Tcp_0 + p.R_tim * p.Q_0;
x0    = [Tj_0; Tcp_0; Tw_0; p.m_0];

%% 2. Modelo linealizado continuo (Ec. 15) y discretización ZOH (Ec. 17)
A = [-1/(p.C_j*p.R_tim),                    1/(p.C_j*p.R_tim),                     0,                                 0;
      1/(p.C_cp*p.R_tim), -(1+p.R_tim*p.UA_0)/(p.C_cp*p.R_tim),         p.UA_0/p.C_cp,         -p.n*p.Q_0/(p.C_cp*p.m_0);
      0,                                         p.UA_0/p.C_w, -(p.UA_0+p.m_0*p.cp_w)/p.C_w, -(1-p.n)*p.Q_0/(p.C_w*p.m_0);
      0,                                                    0,                     0,                           -1/p.tau_p];

Bu = [0; 0; 0; 1/p.tau_p];
Bd = [1/p.C_j, 0;
      0,       0;
      0,       p.m_0*p.cp_w/p.C_w;
      0,       0];
C  = [1, 0, 0, 0];
D  = [0, 0, 0];

% Entradas: [1: MV (u = m_dot_cmd), 2: MD1 (Q_CPU), 3: MD2 (T_win_eff)]
sys_c = ss(A, [Bu, Bd], C, D);
sys_c = setmpcsignals(sys_c, 'MV', 1, 'MD', [2 3], 'MO', 1);
sys_d = c2d(sys_c, Ts, 'zoh');

%% 3. Construcción del objeto MPC (Tabla 4)
Np = 30;  Nc = 6;
mpcObj = mpc(sys_d, Ts, Np, Nc);

% Valores nominales de operación
mpcObj.Model.Nominal.X = [0; 0; 0; 0];   % Estados en desviación respecto a x0
mpcObj.Model.Nominal.U = [p.m_0; p.Q_0; p.Twin_0];
mpcObj.Model.Nominal.Y = Tj_0;

% Factores de escala y pesos
mpcObj.MV.ScaleFactor  = p.m_max - p.m_min;
mpcObj.OV.ScaleFactor  = 10.0;
mpcObj.DV(1).ScaleFactor = 100.0;
mpcObj.DV(2).ScaleFactor = 5.0;

mpcObj.Weights.OV      = 1.0;
mpcObj.Weights.MVRate  = 0.20;
mpcObj.Weights.MV      = 0.0;
mpcObj.Weights.ECR     = 1e4;

% Restricciones físicas y de seguridad térmica (Ec. 20)
mpcObj.MV.Min          = p.m_min;
mpcObj.MV.Max          = p.m_max;
mpcObj.MV.RateMin      = -p.du_max * Ts;
mpcObj.MV.RateMax      =  p.du_max * Ts;
mpcObj.OV.Max          = p.Tj_max;
mpcObj.OV.MaxECR       = 1.0;            % Restricción blanda de seguridad \epsilon

%% 4. Ejecución de los 3 escenarios sobre la planta NO LINEAL
% Escenario 1: Escalón de referencia Tj_ref: 68.48 -> 63.48 degC en t=10 s
s1 = sim_dlc_nonlinear(mpcObj, p, x0, Ts, 80, ...
     @(t) Tj_0 - 5.0*(t >= 10), @(t) p.Q_0, @(t) p.Twin_0, true);
m1 = calc_metrics(s1, p, 10, true);

% Escenario 2A: Escalón de carga Q: 350 -> 430 W en t=10 s (CON Feedforward)
s2_ff = sim_dlc_nonlinear(mpcObj, p, x0, Ts, 80, ...
        @(t) Tj_0, @(t) p.Q_0 + 80*(t >= 10), @(t) p.Twin_0, true);
m2_ff = calc_metrics(s2_ff, p, 10, false);

% Escenario 2B: Escalón de carga Q: 350 -> 430 W en t=10 s (SIN Feedforward)
s2_nf = sim_dlc_nonlinear(mpcObj, p, x0, Ts, 80, ...
        @(t) Tj_0, @(t) p.Q_0 + 80*(t >= 10), @(t) p.Twin_0, false);
m2_nf = calc_metrics(s2_nf, p, 10, false);

% Escenario 3: Estrés extremo (Q=500 W [10..90s], T_win=33 degC [50..140s])
s3 = sim_dlc_nonlinear(mpcObj, p, x0, Ts, 140, ...
     @(t) Tj_0, @(t) p.Q_0 + 150*((t >= 10) & (t < 90)), ...
     @(t) p.Twin_0 + 3.0*(t >= 50), true);

%% 5. Impresión de métricas en consola
fprintf('\n--- ESCENARIO 1 (Escalón de referencia -5 degC) ---\n'); disp(m1);
fprintf('\n--- ESCENARIO 2A (Escalón +80 W, MPC CON Feedforward) ---\n'); disp(m2_ff);
fprintf('\n--- ESCENARIO 2B (Escalón +80 W, MPC SIN Feedforward) ---\n'); disp(m2_nf);

%% 6. Gráficos de validación
figure('Name','Escenario 1: Seguimiento de referencia','Color','w');
subplot(3,1,1); plot(s1.t, s1.Tj,'b','LineWidth',1.6); hold on;
plot(s1.t, s1.ref,'r--','LineWidth',1.3); grid on;
ylabel('T_j [°C]'); legend('T_j (MPC)','Referencia'); title('Escenario 1: Seguimiento de referencia (-5 °C)');
subplot(3,1,2); plot(s1.t, 100*s1.mw/p.m_max,'k','LineWidth',1.6); grid on;
ylabel('Bomba [% máx.]');
subplot(3,1,3); plot(s1.t, s1.P,'m','LineWidth',1.6); grid on;
ylabel('P_{bomba} [W]'); xlabel('Tiempo [s]');

figure('Name','Escenario 2: Escalón de carga térmica (+80 W)','Color','w');
subplot(2,1,1); plot(s2_ff.t, s2_ff.Tj,'b','LineWidth',1.6); hold on;
plot(s2_nf.t, s2_nf.Tj,'r-.','LineWidth',1.5);
plot(s2_ff.t, s2_ff.ref,'k--','LineWidth',1.1); grid on;
ylabel('T_j [°C]'); legend('MPC con Feedforward (MD)','MPC sin Feedforward','Referencia');
title('Escenario 2: Rechazo de escalón de carga térmica (350 \rightarrow 430 W)');
subplot(2,1,2); plot(s2_ff.t, 100*s2_ff.mw/p.m_max,'b','LineWidth',1.6); hold on;
plot(s2_nf.t, 100*s2_nf.mw/p.m_max,'r-.','LineWidth',1.5); grid on;
ylabel('Bomba [% máx.]'); xlabel('Tiempo [s]');

figure('Name','Escenario 3: Estrés extremo y retardo hidráulico','Color','w');
subplot(3,1,1); plot(s3.t, s3.Tj,'b','LineWidth',1.6); hold on;
yline(p.Tj_max,'r--','T_{j,max} = 85 °C','LineWidth',1.3);
plot(s3.t, s3.ref,'k:','LineWidth',1.2); grid on; ylabel('T_j [°C]');
title('Escenario 3: Saturación (500 W), perturbación de CDU (+3 °C) y desaturación');
subplot(3,1,2); plot(s3.t, 100*s3.mw/p.m_max,'k','LineWidth',1.6); grid on;
ylim([0 110]); ylabel('Bomba [% máx.]');
subplot(3,1,3); yyaxis left; plot(s3.t, s3.Q,'LineWidth',1.5); ylabel('Q_{CPU} [W]');
yyaxis right; plot(s3.t, s3.Twin_eff,'LineWidth',1.5); ylabel('T_{w,in}^{eff} [°C]');
grid on; xlabel('Tiempo [s]');

% Exportación en alta resolución (300 DPI) para LaTeX / Overleaf
exportgraphics(figure(1), 'fig_escenario1_referencia.png', 'Resolution', 300);
exportgraphics(figure(2), 'fig_escenario2_carga.png',      'Resolution', 300);
exportgraphics(figure(3), 'fig_escenario3_estres.png',     'Resolution', 300);

%% ================= FUNCIONES AUXILIARES ==================================
function res = sim_dlc_nonlinear(mpcObj, p, x0, Ts, t_end, ref_fn, Q_fn, Twin_fn, use_md)
    N = round(t_end / Ts);
    xc = mpcstate(mpcObj);
    x_curr = x0;
    u_prev = p.m_0;
    t_all = 0; X_all = x0'; U_all = p.m_0; R_all = ref_fn(0);
    Q_all = Q_fn(0); Twe_all = Twin_fn(0); P_all = p.P_0;
    opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

    for k = 0:N-1
        tk = k*Ts;
        tau_d = p.rho_w * p.V_tub / max(x_curr(4), p.m_min);
        Twe_k = Twin_fn(max(0, tk - tau_d));
        if use_md
            v_md = [Q_fn(tk), Twe_k];
        else
            v_md = [p.Q_0, p.Twin_0];
        end
        u_cmd = mpcmove(mpcObj, xc, x_curr(1), ref_fn(tk), v_md);
        u_lim = min(max(u_cmd, u_prev - p.du_max*Ts), u_prev + p.du_max*Ts);
        u_lim = min(max(u_lim, p.m_min), p.m_max);
        u_prev = u_lim;

        [ts, xs] = ode45(@(t,x) dlc_ode(t, x, u_lim, Q_fn, Twin_fn, p), ...
                         linspace(tk, tk+Ts, 11), x_curr, opts);
        t_all = [t_all; ts(2:end)];
        X_all = [X_all; xs(2:end,:)];
        U_all = [U_all; repmat(u_lim, 10, 1)];
        R_all = [R_all; arrayfun(ref_fn, ts(2:end))];
        Q_all = [Q_all; arrayfun(Q_fn, ts(2:end))];
        Twe_seg = arrayfun(@(ti,mwi) Twin_fn(max(0, ti - p.rho_w*p.V_tub/max(mwi,p.m_min))), ts(2:end), xs(2:end,4));
        Twe_all = [Twe_all; Twe_seg];
        P_all = [P_all; p.P_0 * (xs(2:end,4)/p.m_0).^3];
        x_curr = xs(end,:)';
    end
    res = struct('t',t_all,'Tj',X_all(:,1),'Tcp',X_all(:,2),'Tw',X_all(:,3), ...
                 'mw',X_all(:,4),'u',U_all,'ref',R_all,'Q',Q_all,'Twin_eff',Twe_all,'P',P_all);
end

function dx = dlc_ode(t, x, u_lim, Q_fn, Twin_fn, p)
    Tj = x(1); Tcp = x(2); Tw = x(3); mw = max(x(4), 1e-5);
    UA = p.UA_0 * (mw / p.m_0)^p.n;
    tau_d = p.rho_w * p.V_tub / max(mw, p.m_min);
    Twin_eff = Twin_fn(max(0, t - tau_d));
    dx = [ (Q_fn(t) - (Tj - Tcp)/p.R_tim) / p.C_j;
           ((Tj - Tcp)/p.R_tim - UA*(Tcp - Tw)) / p.C_cp;
           (UA*(Tcp - Tw) - mw*p.cp_w*(Tw - Twin_eff)) / p.C_w;
           (u_lim - mw) / p.tau_p ];
end

function m = calc_metrics(s, p, t0, is_step)
    idx = s.t >= t0;
    te = s.t(idx) - t0; ye = s.Tj(idx); re = s.ref(idx); err = re - ye;
    m.IAE   = trapz(te, abs(err));
    m.ISE   = trapz(te, err.^2);
    m.ITAE  = trapz(te, te .* abs(err));
    m.MSE   = m.ISE / te(end);
    m.RMSE  = sqrt(m.MSE);
    m.e_ss  = abs(err(end));
    m.pct_ss = 100 * s.mw(end) / p.m_max;
    m.P_ss  = s.P(end);
    m.E_pump = trapz(te, s.P(idx));
    if is_step
        dR = re(end) - ye(1);
        prog = (ye - ye(1)) / dR;
        m.t_r = te(find(prog >= 0.90, 1)) - te(find(prog >= 0.10, 1));
        m.Mp  = max(0, (max(prog) - 1)*100);
        out   = find(abs(ye - re(end)) > 0.02*abs(dR));
        m.t_s = te(out(end) + 1);
    else
        [m.max_dev, ip] = max(abs(err));
        m.T_peak = ye(ip);
        out = find(abs(err) > 0.10);
        m.t_s_01C = te(out(end) + 1);
    end
end