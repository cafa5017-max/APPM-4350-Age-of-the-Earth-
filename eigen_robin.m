function [s, lambda] = eigen_robin(r_c, r_s, B, K, nB)
% Eigenvalues for k*dT_TS/dr = +B*T_TS at r_c,  T_TS(r_s) = 0  (tau = r*T_TS)
% tau_r(r_c) = b*tau(r_c),  beta = 1/r_c + B/K,  eigenfunction sin(s*(r - r_s))
% d = r_c - r_s < 0  =>  tan(s*d) = s/beta     (B = 0 gives the zero-flux case)
d    = r_c - r_s;                          % negative, -d = shell thickness
b = 1/r_c + B/K;                        % Robin coefficient (1/m)
assert(b > 0, 'beta must be positive so all eigenvalues are positive')
f    = @(m) m.*cos(m*d) - b*sin(m*d);   % no poles
s   = zeros(1,nB);
for n = 1:nB                               % one root in ((n-1/2)*pi/(-d), n*pi/(-d))
    lo = ((n-0.5)*pi + 1e-9)/(-d);
    hi = n*pi/(-d);
    s(n) = fzero(f,[lo hi]);
end
lambda = s.^2;                            % 1/m^2
end
