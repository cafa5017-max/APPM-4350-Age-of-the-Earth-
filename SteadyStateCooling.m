%%__Steady State (lift) for the cooling core__%%

function T_SS = SteadyStateCooling(r, t, K)

run('Parameters.m')

T_core = T_m + (T_0 - T_m) .* exp(-gam .* t);

T_SS = T_s + r_c^2 * (B/K) .* (T_core - T_m) .* (1./r - 1/r_s);

end