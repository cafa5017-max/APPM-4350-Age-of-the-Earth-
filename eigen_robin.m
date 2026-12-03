function [s, lambda] = eigen_robin(r_c, r_s, B, K, nB)
d    = r_c - r_s;                          % negative, -d = shell thickness
b = 1/r_c + B/K;                        % Robin coefficient (1/m)
assert(b > 0, 'beta must be positive so all eigenvalues are positive')
f    = @(m) m.*cos(m*d) - b*sin(m*d);   es
s   = zeros(1,nB);
for n = 1:nB                              
    lo = ((n-0.5)*pi + 1e-9)/(-d);
    hi = n*pi/(-d);
    s(n) = fzero(f,[lo hi]);
end
lambda = s.^2;                          
end
