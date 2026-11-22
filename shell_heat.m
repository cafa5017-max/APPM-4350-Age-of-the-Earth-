%% Radiogenic heating / cooling of a spherical shell (Kelvin's idea, modified)
%
%   dT/dt = (k/r^2) d/dr( r^2 dT/dr ) + (1/(rho*c)) * sum_i gamma_i*exp(-a_i*t)
%   r_c <= r <= r_s,   T(r_c,t) = T_c,   T(r_s,t) = T_s,   T(r,0) = T0(r)
%
% Solution (tau = r*T turns the radial operator into d^2/dr^2):
%   T(r,t) = T_B(r) + sum_n [ phi_n e^{-lam_n t}
%                             + sum_i q_{n,i} * int_0^t e^{-lam_n (t-s) - a_i s} ds ]
%                     * sin(n*pi*(r - r_c)/R) / r
%   R = r_s - r_c,  lam_n = k (n*pi/R)^2,  T_B(r) = A - (A - T_s) r_s / r
%
% Needs MATLAB R2016b+ (implicit expansion, local functions in scripts).

clear; clc;

%% ---------------- Parameters (placeholders: replace with yours) ----------------
p.k   = 1e-6;            % thermal diffusivity            [m^2/s]
p.rho = 3300;            % density                        [kg/m^3]
p.c   = 1200;            % specific heat                  [J/(kg K)]
p.rc  = 3.48e6;          % inner (core) radius            [m]
p.rs  = 6.371e6;         % outer (surface) radius         [m]
p.Tc  = 4000;            % inner boundary temperature     [K]
p.Ts  = 300;             % outer boundary temperature     [K]

yr = 3.156e7;            % seconds per year
% One entry per isotope: heat production at t = 0 [W/m^3] and decay constant [1/s]
%            U-238     U-235     Th-232    K-40
halfLife = [4.468e9   7.04e8    1.405e10  1.248e9] * yr;
p.gamma  = [1.0e-8    0.5e-8    1.0e-8    2.0e-8];   % PLACEHOLDER values
p.a      = log(2) ./ halfLife;

p.T0 = @(r) 3000*ones(size(r));   % initial temperature profile T0(r)
p.N  = 200;                       % number of eigenmodes

%% ---------------- Evaluate ----------------
r = linspace(p.rc, p.rs, 400);
t = [0 0.1 0.5 1 2 4.5] * 1e9 * yr;

T = shellTemp(r, t, p);           % size numel(r) x numel(t)

figure; hold on; box on;
for j = 1:numel(t)
    plot(r/1e3, T(:,j), 'DisplayName', sprintf('t = %.2g Gyr', t(j)/(1e9*yr)));
end
plot(r/1e3, steadyState(r, p), 'k--', 'DisplayName', 'T_B (no heating)');
xlabel('r [km]'); ylabel('T [K]'); legend('Location', 'best');
title('Spherical shell temperature');

% Surface heat flux over time (the quantity Kelvin used)
tt = linspace(0, 4.5e9*yr, 300);
qs = surfaceFlux(tt, p);
figure; plot(tt/(1e9*yr), qs*1e3); box on;
xlabel('t [Gyr]'); ylabel('surface heat flux [mW/m^2]');

%% ---------------- Optional check against pdepe (m = 2 is spherical) ----------------
doCheck = true;
if doCheck
    rm = linspace(p.rc, p.rs, 801);
    Q  = @(tt) sum(p.gamma .* exp(-p.a*tt)) / (p.rho*p.c);
    pdefun = @(x, tt, u, dudx) deal(1, p.k*dudx, Q(tt));
    icfun  = @(x) p.T0(x);
    bcfun  = @(xl, ul, xr, ur, tt) deal(ul - p.Tc, 0, ur - p.Ts, 0);
    sol = pdepe(2, pdefun, icfun, bcfun, rm, t);
    Tser = shellTemp(rm, t, p);
    for j = 2:numel(t)
        fprintf('t = %4.2f Gyr: max |series - pdepe| = %.3g K\n', ...
                t(j)/(1e9*yr), max(abs(Tser(:,j) - sol(j,:).')));
    end
end

%% =============================== Local functions ===============================

function TB = steadyState(r, p)
% T_B(r) = A - (A - T_s) r_s / r, satisfies T_B(r_c) = T_c, T_B(r_s) = T_s
A  = (p.Tc - p.Ts*p.rs/p.rc) / (1 - p.rs/p.rc);
TB = A - (A - p.Ts)*p.rs ./ r;
end

function [lam, phi, qn] = modalCoeffs(p)
% Eigenvalues and expansion coefficients for X_n(r) = sin(n*pi*(r - r_c)/R) / r.
% Weighted inner product <f,g> = int f g r^2 dr, and ||X_n||^2 = R/2.
R   = p.rs - p.rc;
n   = (1:p.N).';
lam = p.k * (n*pi/R).^2;                          % N x 1

% phi_n = <T0 - T_B, X_n> / ||X_n||^2 = (2/R) int (T0 - T_B) r sin(...) dr
rq  = linspace(p.rc, p.rs, max(4001, 40*p.N));    % quadrature grid
F   = p.T0(rq) - steadyState(rq, p);
S   = sin((n*pi/R) * (rq - p.rc));                % N x Nq
phi = (2/R) * trapz(rq, S .* (F .* rq), 2);       % N x 1

% q_{n,i}: projection of the uniform source gamma_i/(rho c) (closed form)
%   int_{rc}^{rs} r sin(n*pi*(r - rc)/R) dr = R/(n*pi) * (r_c - (-1)^n r_s)
In = R ./ (n*pi) .* (p.rc - (-1).^n * p.rs);
qn = (2/R) * In * (p.gamma(:).' / (p.rho*p.c));   % N x M (one column per isotope)
end

function G = decayConv(lam, a, t)
% int_0^t exp(-lam (t - s) - a s) ds = (e^{-a t} - e^{-lam t}) / (lam - a)
% (limit t e^{-a t} when lam = a).  lam: N x 1, t: 1 x Nt -> N x Nt
d = lam - a;
G = (exp(-a*t) - exp(-lam*t)) ./ d;
same = abs(d) < 1e-12*max(abs(lam), abs(a));
if any(same)
    G(same, :) = repmat(t .* exp(-a*t), nnz(same), 1);
end
end

function Tn = timeCoeffs(t, p, lam, phi, qn)
% Time-dependent modal amplitudes, N x Nt
Tn = phi .* exp(-lam * t);
for i = 1:numel(p.a)
    Tn = Tn + qn(:, i) .* decayConv(lam, p.a(i), t);
end
end

function T = shellTemp(r, t, p)
% T(r,t) on a grid: rows are radii, columns are times
r = r(:);  t = t(:).';
R = p.rs - p.rc;
n = 1:p.N;
[lam, phi, qn] = modalCoeffs(p);
X = sin((r - p.rc) * (n*pi/R)) ./ r;              % Nr x N
T = steadyState(r, p) + X * timeCoeffs(t, p, lam, phi, qn);
end

function qs = surfaceFlux(t, p)
% Outward surface heat flux  q = -K dT/dr at r = r_s,  K = k rho c
%   T_B'(r_s) = (A - T_s)/r_s,   X_n'(r_s) = (n*pi/R) (-1)^n / r_s
t = t(:).';
R = p.rs - p.rc;
n = (1:p.N).';
A = (p.Tc - p.Ts*p.rs/p.rc) / (1 - p.rs/p.rc);
[lam, phi, qn] = modalCoeffs(p);
dX   = (n*pi/R) .* (-1).^n / p.rs;
dTdr = (A - p.Ts)/p.rs + dX.' * timeCoeffs(t, p, lam, phi, qn);
qs   = -p.k*p.rho*p.c * dTdr;
end
