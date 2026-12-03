%%__Steady State Temperature__%%

function T_B = SteadyStateSolution(r)

run('Parameters.m')
h = (T_c - (T_s * (r_s/r_c)))/(1 - (r_s/r_c));

T_B = h - ((h - T_s) * r_s)./r;

end
