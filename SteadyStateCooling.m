%%__Steady State (lift) for the cooling core__%%
% T_SS(r,t) = T_s + r_c^2 (B/K) (T_core(t) - T_m) (1/r - 1/r_s)
% satisfies T_SS(r_s) = T_s and K dT_SS/dr (r_c) = -B (T_core(t) - T_m).  K = rho*c*k (Nu = 1) or rho*c*k_eff

function T_SS = SteadyStateCooling(r, t, K)

run('Parameters.m')

T_core = T_m + (T_0 - T_m) .* exp(-gam .* t);

T_SS = T_s + r_c^2 * (B/K) .* (T_core - T_m) .* (1./r - 1/r_s);

end