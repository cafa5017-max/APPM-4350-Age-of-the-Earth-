%%__Initial Condition Coefficient__%%

function  phi = ICCoefficient()

run('Parameters.m');

r = sym('r');
d   = r_s - r_c;                         % shell (annulus) thickness



T_B = SteadyStateSolution(r);   % steady state             
IC  = T_0(:) - T_B;   % T_0 is the initial condition both of which is defined in a separte script defined "ParametersForInitialConditionCoefficient.m"
                      % T_B is the steady-state solution (partial(T)/partial(t) = 0)

nmax = 20; % Number of modes 

phi  = zeros(numel(T_0), nmax);

    for n = 1:nmax
        lambd_n   = n * pi/d;
        eigfunc = sin(lambd_n * (r - r_c));
        phi(:, n)  = (2/d) * int(r.*IC.*eigfunc, r, r_c, r_s);
% Run a check on run time for higher mode count. For reference n = 1000 should be ~ 20 min         
        %if mod(n,50) == 0, fprintf('mode %d of %d, %.0f s\n', n, nmax, toc), end 
    end

end



