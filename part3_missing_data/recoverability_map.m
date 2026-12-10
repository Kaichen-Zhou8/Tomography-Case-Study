function [rmap, Z] = recoverability_map(A, K, lambda)


n  = size(A,2);  % number of pixels
AK = A(K,:); 
G  = full(AK'*AK);  % n-by-n Gram matrix, dense for the solve
Z  = (G + lambda*speye(n)) \ G;   % one square solve (G + lambda I) Z = G, no inverse
rmap = full(diag(Z));  % diag(Z) = diag(R_K), as an n-vector
%% TODO: row selection, Gram matrix, backslash, extract diagonal.
end
