function mpcObj = mpc_del_grupo()
% Copia de las secciones 1 a 3 de Diseno_control_MPC.m, aislada del workspace.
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

end
