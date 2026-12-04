%%__Radially symmetric conduction and effective diffusivity (convection) with radiogenic heating__%%

%%==============================================================================================================================================================
%% T = T_B(r) + sum_{n=1} [phi_n * e^(- k/pc * (lambd_n)^.2 * t) + int_{0 < s < t} q_n * e^(- k/pc * (lambd_n)^2 * [t-s] - a*s)ds] * sin([lambd_n * (r-r_c)])/r
%%==============================================================================================================================================================

%% Important: If you wish to alter the number of modes for a run please go to the parameters file and switch "nmax" to desired number of modes

close all
clear
clc

run('Parameters.m')
 
syms r t 
d = r_s - r_c;
q = IsotopeHeatingCoefficients();
phi = InitialConditionCoefficient();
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
        %if mod(n,50) == 0, fprintf('mode %d of %d, %.0f s\n', n, nmax, toc), end 
   
end

T_r = SteadyStateSolution(r) + sum(T_h);

%% Efficitive diffusivity case; Dirichlet BC %%

z = r_s - r_c; 
Ra = (rho * g * b_v * (T_c - T_s) * z^3) / (mu * k);
Nu = 0.225 * (Ra)^(1/3);
k_eff = Nu * k; 
T_eff = sym(zeros(1, nmax));

for n = 1 : nmax

    lambd_n = (n * pi)/d; 
    b_eff = k_eff .* lambd_n^2; 
    cf.q = @(ax, t) (exp(-ax * t) - exp(-b_eff * t))./ (b_eff - ax); % closed form solution to int{0 < s < t} exp(-b(t-s)-as)ds
    Iso_n(n) = q.Th_232(n) .*cf.q(a.Th_232, t) + q.U_235(n) .* cf.q(a.U_235, t) ...
             + q.U_238(n) .* cf.q(a.U_238, t) + q.K_40(n) .* cf.q(a.K_40, t);

    coeff(n) = phi(n).*exp(-b_eff.*t) + Iso_n(n);
    T_eff(n) = coeff(n) .* (sin(lambd_n .* (r - r_c))/r);

% Run a check on run time for higher mode count. For reference n = 1000 should be ~ 20 min         
        %if mod(n,50) == 0, fprintf('mode %d of %d, %.0f s\n', n, nmax, toc), end 
   %% IMPORTANT

% Please note that this was on my machine and with omptimal internet
% connection 
end

T_reff = SteadyStateSolution(r) + sum(T_eff);

%% Heat flow through each radius, and the 46 TW time (T_r)
yr  = 365.25*24*3600;                 % seconds per year
Gyr = 1e9*yr;                         % seconds per Gyr
t_max   = 5;                          % Gyr
t_mark  = 4.5;                        % Gyr, highlighted time

% Q(r,t) = -K * dT/dr * 4*pi*r^2  (K = rho*c*k is conductivity; k is diffusivity)
K_cond   = rho * c * k;                % W/(m K), about 5.6 with your parameters
Q_target = 46;                         % TW, Jaupart 46 +/- 3
purple   = [0.80 0.30 1.00];           % vivid violet: I like purple, but feel free to switch to whatever color you wish
red      = [0.80 0.15 0.10];           % 4.5 Gyr line and markers
label    = {'FontWeight', 'bold', 'FontSize', 10, ...
            'BackgroundColor', [0.10 0.10 0.10], 'Margin', 2};

tic
dTdr_fun = matlabFunction(diff(T_r, r), 'Vars', [r t], 'Optimize', false);
fprintf('\nGradient function built in %.1f s\n', toc)
Qfun = @(rr, tt) -K_cond .* dTdr_fun(rr, tt) .* 4*pi*rr.^2 / 1e12;   % TW through radius rr

t_Q = linspace(0.01, 10, 4000) * Gyr;  % skip t = 0 (flux is singular there)
Q_t = Qfun(r_s, t_Q);                  % surface heat flow, TW

t46 = NaN;
dQ  = Q_t - Q_target;
i   = find(dQ(1:end-1) > 0 & dQ(2:end) <= 0, 1);       % first time Q falls to 46 TW
if ~isempty(i)
    t46 = (t_Q(i) + (t_Q(i+1)-t_Q(i)) * dQ(i)/(dQ(i)-dQ(i+1))) / Gyr;
else
    warning('Q(t) ranges from %.1f to %.1f TW and does not reach %d TW within 10 Gyr.', ...
            min(Q_t), max(Q_t), Q_target);
end

%% Plot surface heat flow Q(t), with the 4.5 Gyr and 46 TW intersections
figure('Name', 'Q(t)'); hold on; grid on; box on
plot(t_Q/Gyr, Q_t, 'LineWidth', 1.5, 'Color', [0.45 0.65 1.00], 'DisplayName', 'Surface heat flow, T_r');
yline(Q_target, '--', 'Color', purple, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(t_mark, '--', sprintf('%.1f Gyr', t_mark), 'Color', red, 'LineWidth', 1.2, ...
      'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
set(gca, 'YScale', 'log');

% Intersection with the 4.5 Gyr line
Q45 = Qfun(r_s, t_mark*Gyr);
plot(t_mark, Q45, 'o', 'MarkerFaceColor', red, 'MarkerEdgeColor', 'none', ...
     'MarkerSize', 6, 'HandleVisibility', 'off');
text(t_mark - 0.04, Q45, sprintf('%.1f Gyr: %.1f TW', t_mark, Q45), ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', [1 0 0], label{:});

% Intersection with the 46 TW line
if ~isnan(t46)
    xline(t46, '--', 'Color', purple, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    plot(t46, Q_target, 'o', 'MarkerFaceColor', purple, 'MarkerEdgeColor', 'none', ...
         'MarkerSize', 6, 'HandleVisibility', 'off');
    text(t46 + 0.04, Q_target, sprintf('%d TW: %.2f Gyr', Q_target, t46), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Color', purple, label{:});
end

% "46 TW" tag at the right end of the horizontal line
yl = ylim;  xl = xlim;
text(xl(2), Q_target, sprintf('%d TW', Q_target), 'Color', purple, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', label{:});
ylim(yl); xlim(xl);

xlabel('t (Gyr)'); ylabel('Surface heat flow Q (TW)'); title('Surface heat flow, T_r');
legend('Location', 'best'); grid on; hold off


%% Plot for the radially symmetric effective conduction case (Nu ≠ 1) %%

%% Heat flow through each radius, and the 46 TW time (T_r)
% Q(r,t) = -K * dT/dr * 4*pi*r^2  (K = rho*c*k is conductivity; k is diffusivity)
K_eff   = rho * c * k_eff;                % W/(m K), about 5.6 with your parameters
Q_target = 46;                         % TW, Jaupart 46 +/- 3
purple   = [0.80 0.30 1.00];           % vivid violet--> I like purple 
red      = [0.80 0.15 0.10];           % 4.5 Gyr line and markers
label    = {'FontWeight', 'bold', 'FontSize', 10, ...
            'BackgroundColor', [0.10 0.10 0.10], 'Margin', 2};

tic
dTdr_fun = matlabFunction(diff(T_reff, r), 'Vars', [r t], 'Optimize', false);
fprintf('\nGradient function built in %.1f s\n', toc)
Qfun = @(rr, tt) -K_eff .* dTdr_fun(rr, tt) .* 4*pi*rr.^2 / 1e12;   % TW through radius rr

t_Q = linspace(0.01, 10, 4000) * Gyr;  % skip t = 0 (as flux is singular there)
Q_t = Qfun(r_s, t_Q);                  % surface heat flow, TW

t46 = NaN;
dQ  = Q_t - Q_target;
i   = find(dQ(1:end-1) > 0 & dQ(2:end) <= 0, 1);       % first time Q falls to 46 TW
if ~isempty(i)
    t46 = (t_Q(i) + (t_Q(i+1)-t_Q(i)) * dQ(i)/(dQ(i)-dQ(i+1))) / Gyr;
else
    warning('Q(t) ranges from %.1f to %.1f TW and does not reach %d TW within 10 Gyr.', ...
            min(Q_t), max(Q_t), Q_target);
end

%% Plot surface heat flow Q(t), with the 4.5 Gyr and 46 TW intersections %%
figure('Name', 'Q_eff(t)'); hold on; grid on; box on
plot(t_Q/Gyr, Q_t, 'LineWidth', 1.5, 'Color', [0.45 0.65 1.00], 'DisplayName', 'Surface heat flow, T_r');
yline(Q_target, '--', 'Color', purple, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(t_mark, '--', sprintf('%.1f Gyr', t_mark), 'Color', red, 'LineWidth', 1.2, ...
      'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
set(gca, 'YScale', 'log');

% Intersection with the 4.5 Gyr line
Q45 = Qfun(r_s, t_mark*Gyr);
plot(t_mark, Q45, 'o', 'MarkerFaceColor', red, 'MarkerEdgeColor', 'none', ...
     'MarkerSize', 6, 'HandleVisibility', 'off');
text(t_mark - 0.04, Q45, sprintf('%.1f Gyr: %.1f TW', t_mark, Q45), ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', [1 0 0], label{:});

% Intersection with the 46 TW line
if ~isnan(t46)
    xline(t46, '--', 'Color', purple, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    plot(t46, Q_target, 'o', 'MarkerFaceColor', purple, 'MarkerEdgeColor', 'none', ...
         'MarkerSize', 6, 'HandleVisibility', 'off');
    text(t46 + 0.04, Q_target, sprintf('%d TW: %.2f Gyr', Q_target, t46), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Color', purple, label{:});
end

% "46 TW" tag at the right end of the horizontal line
yl = ylim;  xl = xlim;
text(xl(2), Q_target, sprintf('%d TW', Q_target), 'Color', purple, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', label{:});
ylim(yl); xlim(xl);

xlabel('t (Gyr)'); ylabel('Surface heat flow Q (TW)'); title('Surface heat flow, T_r');
legend('Location', 'best'); grid on; hold off