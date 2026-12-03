%% Parameters %%

% r_s ~ distance to the earth surface relative to the origin (dead center of the earth)
% r_c ~ distance to the the core relative to the origin
% T_c ~ temperature at the core (modern value)
% T_s ~ temperature at the surface (modern value)
%

% Units: 
% [radii] = [km]
% [Temperature] = [K]
% [Mass] = [kg]


nmax = 500; % Number of modes for a run 

r_c = 3.485e6;  
                    % change these later. 
r_s = 6.371e6;  

T_c = 4100;     T_s = 288; % Frost et. al and

T_0 = 7000; % Rough initial temp value in K. Zahnle et.al  

c = 1250; % Rough heat capacitance value of the mantle 

M = 4.0312 * 1e24; % Mantle mass 

k = 1e-6; % Rough estimate of thermal diffusivity of the mantle

V = 4/3 * pi * (r_s^3 - r_c^3); % Volume of the mantle 

rho = M / V; % Mantle density 

b_v = 3 * 1e-5; % Volumetric coefficient of thermal expansion. It is worth noting that this value gets smaller with depth, however this is the most agreed up value to use

g = 10; % mean gravity of the mantle, worth noting that this value increases with depth.

mu = 1e21; % Mean viscosity of the Mantle obtained from T&S 

%% IsotopeParameter %%

% Decay Constants [s^-1]:
a.Th_232 = 1.56 * 1e-18;

a.U_235 = 31.223 * 1e-18;

a.U_238 = 4.916 * 1e-18; 

a.K_40 = 17.40 * 1e-18; 

% Heating Values [W]
%w = 5;   % indexing to account for uncertainty in heating values (can be taken out at a later date)

Q.Th_232 = 9.9 * 1e12; %linspace(9.9  - 0.9, 9.9  + 0.9, w) .* 1e12;

Q.U_235  = 29.1 * 1e12; %linspace(29.1 - 2.9, 29.1 + 2.9, w) .* 1e12;

Q.U_238  = 15.3 * 1e12; %linspace(15.3 - 1.5, 15.3 + 1.5, w) .* 1e12;

Q.K_40   = 40.6 * 1e12; %linspace(40.6 - 4.3, 40.6 + 4.3, w) .* 1e12;

T_m = 2692;    % Frost et al. 2022 (mantle adiabat at 2891 km depth) in K

B   = 5.0e-5;     % k/l from Frost's inputs

M_c = 1.94e24;    % standard value, not looked up

c_c = 840;        

A_c = 4*pi*r_c^2; % CMB area

gam = B*A_c/(M_c*c_c);
