%%__Initial condition coefficient (phi_n) and forcing coefficients (q_n) for the cooling core__%%
% eigenfunction  sin(s_n (r - r_s)),  weight 1 on [r_c, r_s],  norm N_n = L/2 - sin(2 s_n L)/(4 s_n)
% phi_n = <r (T_0 - T_SS(r,0)), sin> / N_n
% q_n(t) = <r Qhat, sin>/N_n,   Qhat = H_iso(t) - dT_SS/dt
% Closed forms (u = r - r_s, d = r_c - r_s < 0):
%   I0_n = int r sin(s(r-r_s)) dr                 = (r_s cos(s d) - r_s + d cos(s d))/s - sin(s d)/s^2
%   I1_n = int (1 - r/r_s) sin(s(r-r_s)) dr       = (sin(s d)/s^2 - d cos(s d)/s)/r_s

function [phi, q, qcore] = CoolingCoefficients(s, K)

run('Parameters.m')

d  = r_c - r_s;
L  = r_s - r_c;
s  = s(:).';                                   % 1 x nmax

N  = L/2 - sin(2*s*L)./(4*s);
I0 = (r_s*cos(s*d) - r_s + d*cos(s*d))./s - sin(s*d)./s.^2;
I1 = (sin(s*d)./s.^2 - d*cos(s*d)./s)/r_s;

% initial condition: r (T_0 - T_SS(r,0)) = (T_0 - T_s) r - r_c^2 (B/K)(T_0 - T_m)(1 - r/r_s)
phi = ((T_0 - T_s)*I0 - r_c^2*(B/K)*(T_0 - T_m)*I1) ./ N;

% radiogenic forcing, H_i = Q_i/(M c) (uniform), time dependence exp(-a_i t)
H.Th_232 = Q.Th_232/(M*c);   H.U_235 = Q.U_235/(M*c);
H.U_238  = Q.U_238/(M*c);    H.K_40  = Q.K_40/(M*c);
q.Th_232 = H.Th_232 * I0 ./ N;
q.U_235  = H.U_235  * I0 ./ N;
q.U_238  = H.U_238  * I0 ./ N;
q.K_40   = H.K_40   * I0 ./ N;

% core-cooling forcing, -dT_SS/dt = gam (T_0 - T_m) e^(-gam t) r_c^2 (B/K)(1/r - 1/r_s), time dependence exp(-gam t)
qcore = gam*(T_0 - T_m) * r_c^2*(B/K) * I1 ./ N;

end