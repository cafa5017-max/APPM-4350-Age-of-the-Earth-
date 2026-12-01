%% -( r_c * sqrt(lambda) * k ) / h = tan(sqrt(lambda)(r_c-r_s)
clear;
close all;
r_c = 3.485*10^6;
r_s = 6.371*10^6;
k_mantle = 4;
k_mantle_core_boundary = 9;
delta_lowercase =  200*10^3;
h = k_mantle_core_boundary / delta_lowercase;
H = h / k_mantle;
L = r_s - r_c; % instead of -r_c since that describes heat flow in the opposite direction
% Solve for lambda numerically using a root-finding function
% (solved in z = sqrt(lambda)*L with tan multiplied out, so no poles or complex values)
solvingForLambda = @(z) H*L*sin(z) + z.*cos(z);
n = 1;   % which eigenvalue we want
z = fzero(solvingForLambda, [(n-0.5)*pi, n*pi]);
lambda = (z/L)^2;

%% Plot the eigenvalue condition and the eigenfunction
z_plot = linspace(0.01, 5*pi, 5000);
tan_side = tan(z_plot);
tan_side(abs(tan_side) > 50) = NaN;   % break the line at the tan poles
line_side = -z_plot / (H*L);

figure;
plot(z_plot, tan_side, 'b'); hold on;
plot(z_plot, line_side, 'r');
plot(z, tan(z), 'ko', 'MarkerSize', 8, 'LineWidth', 1.5);
yline(0, 'k:');
ylim([-10 10]);
xlabel('z = sqrt(\lambda) (r_s - r_c)');
ylabel('value');
legend('tan(z)', '-z / (HL)', sprintf('root n = %d', n), 'Location', 'best');
title('Eigenvalue condition: tan(z) = -z/(HL)');
grid on;
