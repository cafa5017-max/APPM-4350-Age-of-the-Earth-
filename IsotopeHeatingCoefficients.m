%%__Radiogenic Heating coefficients (q_n)__%%

function ExternalHeating = IsotopeHeatingCoefficients()
run('Parameters.m')
r = sym('r');
d = r_s - r_c; 

H.Th_232 = (1/(M*c)) * Q.Th_232;
H.U_235 = (1/(M*c)) * Q.U_235;
H.U_238 = (1/(M*c)) * Q.U_238;
H.K_40 = (1/(M*c)) * Q.K_40; 

q.Th_232 = zeros(1, nmax);
q.U_235 = zeros(1, nmax);
q.U_238 = zeros(1, nmax);
q.K_40 = zeros(1, nmax);

    for n = 1:nmax
        
        lambd_n = (n * pi)/d; 

        eigenfunc_n = sin(lambd_n * (r - r_c));

        q.Th_232(n) = (2/d) * double(int(r .* H.Th_232 .* eigenfunc_n, r, r_c, r_s));
        q.U_235(n) =  (2/d) * double(int(r .* H.U_235 .* eigenfunc_n, r, r_c, r_s));
        q.U_238(n) = (2/d) * double(int(r .* H.U_238 .* eigenfunc_n, r, r_c, r_s));
        q.K_40(n) =  (2/d) * double(int(r .* H.K_40 .* eigenfunc_n, r, r_c, r_s)); 


    end
    
    %ExternalHeating = q
end

