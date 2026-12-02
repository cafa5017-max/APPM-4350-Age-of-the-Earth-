
% plot_eigen.m  -- eigenvalues for the Robin condition, one plot
% tan(sqrt(lambda)*d) = sqrt(lambda)/beta,   d = r_c - r_s,   beta = 1/r_c + B/K
clear; clc; close all
r_c = 3.485e6;  r_s = 6.371e6;  d = r_c - r_s;     % d negative
B   = 5.5e-5;                                      % heat transfer coefficient (W/m^2/K)
K   = 621.27;                                      % effective conductivity K_eff (W/m/K)
nB  = 6;
 
[s, lambda] = eigen_robin(r_c, r_s, B, K, nB);    % s = sqrt(lambda) (1/m)
b = 1/r_c + B/K;
 
disp(table((1:nB).', s.', lambda.', 'VariableNames',{'n','sqrt_lambda_1_per_m','lambda_1_per_m2'}))
 
sc  = 1e6;                                          % plot sqrt(lambda) in units of 1e-6 1/m
m  = linspace(1e-9, (nB+0.5)*pi/(-d), 30000);      % sqrt(lambda) axis (1/m)
tn = tan(m*d);  tn(abs(tn) > 30) = NaN;            % break the curve at the asymptotes
 
figure('Color','w')
plot(m*sc, tn, 'b', 'LineWidth', 1.3); hold on      % tan(sqrt(lambda) d)
plot(m*sc, m/b, 'r', 'LineWidth', 1.3)           % sqrt(lambda)/beta, positive slope 1/beta
plot(s*sc, s/b, 'ko', 'MarkerFaceColor', 'k')  % eigenvalues = intersections
for n = 1:nB
    text(s(n)*sc, s(n)/b, sprintf('  n=%d', n), 'VerticalAlignment','top')
end
xlim([0 m(end)*sc]); ylim([0 30]); grid on
xlabel('\surd\lambda  (10^{-6} m^{-1})'); ylabel('y')
legend('tan(\surd\lambda\, d)', '\surd\lambda / b', 'eigenvalues', 'Location','northwest')
title(sprintf('Eigenvalues: intersections of tan(\\surd\\lambda d) and \\surd\\lambda/b  (B = %.1e W/m^2/K)', B))
 