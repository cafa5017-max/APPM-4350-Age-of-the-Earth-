%%__Radially symmetric conduction with radiogenic heating__%%

%%==============================================================================================================================================================
%% T = T_B(r) + sum_{n=1} [phi_n * e^(- k/pc * (lambd_n)^.2 * t) + int_{0 < s < t} q_n * e^(- k/pc * (lambd_n)^2 * [t-s] - a*s)ds] * sin([lambd_n * (r-r_c)])/r
%%==============================================================================================================================================================

close all
clear
clc

run('Parameters.m')
 
syms r t 
d = r_s - r_c;

q = IsotopeHeatingCoefficients();

phi = InitialConditionCoefficient();

nmax = 20; 

Iso_n = sym(zeros(1, nmax));

coeff = sym(zeros(1,nmax));

T_h = sym(zeros(1, nmax));

for n = 1 : nmax

    lambd_n = (n * pi)/d; 

    b = k .* lambd_n^2; 

    cf.q = @(ax, t) (exp(-ax * t) - exp(-b * t))./ (b - ax); % closed form solution to int{0 < s < t} exp(-b(t-s)-as)ds

    Iso_n(n) = q.Th_232(n) .*cf.q(a.Th_232, t) + q.U_235(n) .* cf.q(a.U_235, t) ...
             + q.U_238(n) .* cf.q(a.U_238, t) + q.K_40(n) .* cf.q(a.K_40, t);

    coeff(n) = phi(n).*exp(-b.*t) + Iso_n(n);

    T_h(n) = coeff(n) .* (sin(lambd_n .* (r - r_c))/r);

% Run a check on run time for higher mode count. For reference n = 1000 should be ~ 20 min         
        if mod(n,50) == 0, fprintf('mode %d of %d, %.0f s\n', n, nmax, toc), end 
   
end

T = SteadyStateSolution(r) + sum(T_h);

% Generate 3 plots: T(r,t), T(r), and T(t) 