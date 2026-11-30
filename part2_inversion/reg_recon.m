function xh = reg_recon(A, y, lambda)
% REG_RECON  x_lambda = argmin ||A x - y||^2 + lambda ||x||^2  (Section C.2)
%   Solves the smaller square system: n-by-n if n <= m, otherwise m-by-m.
%   y may have several columns.

[m, n] = size(A);

if n <= m
    % A_lambda^dagger = (A'A + lambda I)^(-1) A'
    G   = A'*A + lambda*speye(n); 
    rhs = A'*y; 
    xh  = G \ rhs;
else
    % A_lambda^dagger = A' (A A' + lambda I)^(-1)
    H  = A*A' + lambda*speye(m);
    z  = H \ y;
    xh = A' * z;
end
end
