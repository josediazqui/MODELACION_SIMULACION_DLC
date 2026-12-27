function [u,z] = paso_PID(Tj,r,z,activar)
% Estado z = [integral, derivada, Tj previa, orden previa].
% Tj y r en grados Celsius. El caudal se expresa en kg/s.
if nargin < 4, activar = true; end
if isempty(z), z = [0.012 0 Tj 0.012]; end
Ts = 0.5;  Tf = 0.5;  Tt = 5;
Kp = 0.0065;  Ki = 0.00078;  Kd = 0.006;
e = Tj - r;
D = (Tf*z(2) + Kd*(Tj-z(3))) / (Tf+Ts);
v = Kp*e + z(1) + D;
du = min(max(v-z(4), -0.005*Ts), 0.005*Ts);
u = min(max(z(4)+du, 0.004), 0.025);
I = z(1) + Ts*Ki*e + activar*(Ts/Tt)*(u-v);
z = [I D Tj u];
end
