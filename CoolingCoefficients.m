function [phi, q, qcore] = CoolingCoefficients(s, K)
% All coeeficents for the Robin (cooling) case are located here for
% simplicty and time


run('Parameters.m')

syms x t
s  = s(:).';
ns = numel(s);

T_SS0   = SteadyStateCooling(x, 0, K);
dTSSdt0 = subs(diff(SteadyStateCooling(x, t, K), t), t, 0);

H.Th_232 = Q.Th_232/(M*c);   
H.U_235 = Q.U_235/(M*c);
H.U_238  = Q.U_238/(M*c);   
H.K_40  = Q.K_40/(M*c);

N      = zeros(1, ns);
I_phi  = zeros(1, ns);
I_H    = zeros(1, ns);
I_core = zeros(1, ns);

for n = 1:ns
    y = sin(s(n)*(x - r_s));
    N(n)      = double(int(y^2, x, r_c, r_s));
    I_phi(n)  = double(int(x*(T_0 - T_SS0)*y, x, r_c, r_s));
    I_H(n)    = double(int(x*y,x, r_c, r_s));
    I_core(n) = double(int(x*(-dTSSdt0)*y, x, r_c, r_s));
end

phi = I_phi ./ N;

q.Th_232 = H.Th_232 * I_H ./ N;
q.U_235  = H.U_235  * I_H ./ N;
q.U_238  = H.U_238  * I_H ./ N;
q.K_40   = H.K_40   * I_H ./ N;

qcore = I_core ./ N;

end