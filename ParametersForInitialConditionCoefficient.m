%%__Parameters for InitialConditionCoefficient__%%

% Units: 
% [radii] = [km]
% [Temperature] = [K]


r_c = 3.485e6;  
                    % change these later. 
r_s = 6.371e6;  

T_c = 3500;     T_s = 288; % T_c ~ temp at core/mantle      T_s ~ temp at surface/mantle 

T_0 = 4000:500:7000; % Initial temp ranged from 4000 to 7000 in steps of 500

nmax = 1000; % Number of modes 