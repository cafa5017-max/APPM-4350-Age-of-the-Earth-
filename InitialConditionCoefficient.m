function  phi = phi_n()

% d ~ distance between the upper core to surface
% r_s ~ distance to the earth surface relative to the origin (dead center of the earth)
%r_c ~ distance to the the core relative to the origin
%
%

run('ParametersForInitialConditionCoefficient.m');


d   = r_s - r_c;                         % shell (annulus) thickness
r   = linspace(r_c, r_s, 20001);         % integration grid from core to surface

T_B = T_s + (T_c - T_s)*(1./r - 1/r_s)/(1/r_c - 1/r_s);   % steady state             
IC  = T_0(:) - T_B;   % T_0 is the initial condition both of which is defined in a separte script defined "ParametersForInitialConditionCoefficient.m"
                      % T_B is the steady-state solution (partial(T)/partial(t) = 0)

phi  = zeros(numel(T_0), nmax);

    for n = 1:nmax
        lam_n   = n*pi/d;
        eigfunc = sin(lam_n*(r - r_c));
        phi(:, n)  = (2/d)*trapz(r, r.*IC.*eigfunc, 2); % go back later and find actual value for phi   
    end

end




