%%__Initial Condition Coefficient__%%

function  phi = phi_n()

run('Parameters.m');

d   = r_s - r_c;                         % shell (annulus) thickness
r   = linspace(r_c, r_s, 20001);         % integration grid from core to surface


T_B = SteadyStateSolution(r);   % steady state             
IC  = T_0(:) - T_B;   % T_0 is the initial condition both of which is defined in a separte script defined "ParametersForInitialConditionCoefficient.m"
                      % T_B is the steady-state solution (partial(T)/partial(t) = 0)

nmax = 1000; % Number of modes 

phi  = zeros(numel(T_0), nmax);

    for n = 1:nmax
        lambd_n   = n * pi/d;
        eigfunc = sin(lambd_n * (r - r_c));
        phi(:, n)  = (2/d) * trapz(r, r.*IC.*eigfunc, 2); % go back later and find actual value for phi   
    end

end



