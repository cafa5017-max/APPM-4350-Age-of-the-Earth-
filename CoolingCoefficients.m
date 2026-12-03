function [phi, q, qcore] = CoolingCoefficients(s, K)

run('Parameters.m')

syms x t
s  = s(:).';
ns = numel(s);

T_SS0   = SteadyStateCooling(x, 0, K);
dTSSdt0 = subs(diff(SteadyStateCooling(x, t, K), t), t, 0);

N      = zeros(1, ns);
I_phi  = zeros(1, ns);
I_Q    = zeros(1, ns);
I_core = zeros(1, ns);

for n = 1:ns
    y = sin(s(n)*(x - r_s));
    N(n)      = double(int(y^2, x, r_c, r_s));
    I_phi(n)  = double(int(x*(T_0 - T_SS0)*y, x, r_c, r_s));
    I_Q(n)    = double(int(x*y,x, r_c, r_s));
    I_core(n) = double(int(x*(-dTSSdt0)*y,x, r_c, r_s));
end

phi = I_phi ./ N;

q.Th_232 = Q.Th_232 * I_Q ./ N;
q.U_235  = Q.U_235  * I_Q ./ N;
q.U_238  = Q.U_238  * I_Q ./ N;
q.K_40   = Q.K_40   * I_Q ./ N;

qcore = I_core ./ N;

end