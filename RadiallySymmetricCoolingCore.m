close all
clear
clc

% To access coefficeients please go to CoolingCoreCoefficients, which
% contains all the coefficients for the Robin case

% Also sorry for the lack of comments, time did not permit the ability to
% put them in. If I have time I will go back and insert comments expaining
% what the code is doing and variables mean

run('Parameters.m')

syms r t u
[s, lambd] = eigen_robin(r_c, r_s, 0, 1, nmax);

z = r_s - r_c;  % since z = -d
Ra = (rho * g * b_v * (T_c - T_s) * z^3) / (mu * k);
Nu = 0.225 * (Ra)^(1/3);
k_eff = Nu * k;
K_eff = rho * c * k_eff;
[phi, q, qcore] = CoolingCoefficients(s, K_eff);

Iso_n = sym(zeros(1, nmax));
coeff = sym(zeros(1, nmax));
T_eff = sym(zeros(1, nmax));

for n = 1 : nmax

    lambd_n = s(n);
    b_eff = k_eff .* lambd_n^2;

    conv = @(ax) int(exp(-b_eff*(t - u) - ax*u), u, 0, t);
    Iso_n(n) = q.Th_232(n) .* conv(a.Th_232) + q.U_235(n) .* conv(a.U_235) ...
             + q.U_238(n)  .* conv(a.U_238)  + q.K_40(n)  .* conv(a.K_40) ...
             + qcore(n)    .* conv(gam);

    coeff(n) = phi(n).*exp(-b_eff.*t) + Iso_n(n);
    T_eff(n) = coeff(n) .* (sin(lambd_n .* (r - r_s))/r);

% Run a check on run time for higher mode count. For reference n = 1000 should be ~ 20 min         
        %if mod(n,50) == 0, fprintf('mode %d of %d, %.0f s\n', n, nmax, toc), end 
   %% IMPORTANT

% Please note that this was on my machine and with omptimal internet
% connection 

end

T_reff = SteadyStateCooling(r, t, K_eff) + sum(T_eff);

yr  = 365.25*24*3600;
Gyr = 1e9*yr;
t_max   = 5;
t_mark  = 4.5;

Q_target = 46;
purple   = [0.80 0.30 1.00];
red      = [0.80 0.15 0.10];
label    = {'FontWeight', 'bold', 'FontSize', 10, ...
            'BackgroundColor', [0.10 0.10 0.10], 'Margin', 2};

tic
dTdr_fun = matlabFunction(diff(T_reff, r), 'Vars', [r t], 'Optimize', false);
fprintf('\nGradient function built in %.1f s\n', toc)
Qfun = @(rr, tt) -K_eff .* dTdr_fun(rr, tt) .* 4*pi*rr.^2 / 1e12;

t_Q = linspace(0.01, 10, 4000) * Gyr;
Q_t = Qfun(r_s, t_Q);

t46 = NaN;
dQ  = Q_t - Q_target;
i   = find(dQ(1:end-1) > 0 & dQ(2:end) <= 0, 1);
if ~isempty(i)
    t46 = (t_Q(i) + (t_Q(i+1)-t_Q(i)) * dQ(i)/(dQ(i)-dQ(i+1))) / Gyr;
else
    warning('Q(t) ranges from %.1f to %.1f TW and does not reach %d TW within 10 Gyr.', ...
            min(Q_t), max(Q_t), Q_target);
end

figure('Name', 'Q_eff(t)'); hold on; grid on; box on
plot(t_Q/Gyr, Q_t, 'LineWidth', 1.5, 'Color', [0.45 0.65 1.00], 'DisplayName', 'Surface heat flow, T_{eff}');
yline(Q_target, '--', 'Color', purple, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(t_mark, '--', sprintf('%.1f Gyr', t_mark), 'Color', red, 'LineWidth', 1.2, ...
      'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
set(gca, 'YScale', 'log');

Q45 = Qfun(r_s, t_mark*Gyr);
plot(t_mark, Q45, 'o', 'MarkerFaceColor', red, 'MarkerEdgeColor', 'none', ...
     'MarkerSize', 6, 'HandleVisibility', 'off');
text(t_mark + 0.04, Q45, sprintf('%.1f Gyr: %.1f TW', t_mark, Q45), ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Color', [1 0 0], label{:});

if ~isnan(t46)
    xline(t46, '--', 'Color', purple, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    plot(t46, Q_target, 'o', 'MarkerFaceColor', purple, 'MarkerEdgeColor', 'none', ...
         'MarkerSize', 6, 'HandleVisibility', 'off');
    text(t46 - 0.04, Q_target, sprintf('%d TW: %.2f Gyr', Q_target, t46), ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', purple, label{:});
end

yl = ylim;  xl = xlim;
text(xl(2), Q_target, sprintf('%d TW', Q_target), 'Color', purple, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', label{:});
ylim(yl); xlim(xl);

xlabel('t (Gyr)'); ylabel('Surface heat flow Q (TW)'); title('Surface heat flow, T_{eff}');
legend('Location', 'best'); grid on; hold off