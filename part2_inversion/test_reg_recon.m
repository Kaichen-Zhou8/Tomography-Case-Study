clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_project.m'));
reg_recon_test();
function reg_recon_test()
% TEST_REG_RECON  Tests (i)-(iii) from Section C.3.   Task: C08
%   (i)   tiny lambda  : reg_recon = (A'A)^-1 A'y = pinv(A)*y
%   (ii)  both forms   : n-by-n form = m-by-m form (both branches of reg_recon)
%   (iii) PSF columns  : reg_recon(A, A(:,j), lambda) = column j of R = A_lambda^dagger A
%   Everything here is bench size only, because pinv and explicit R are bench-only tools.

rng(1);
results = [];  
p = 16;  q = 12;
[P, Q, D, ~] = make_geometry(p, q);% bench geometry: n = 256, m = 864
A = make_forward(P, Q, D, 0.8/p);                
% w in unit-square units = w_pixels / p
[m, n] = size(A);
X0 = make_phantom(p);                            
% swap for get_phantom(16,'shepp') when implemented
x  = X0(:);                                      
% stacked n-vector
[y, ~] = measure(A, x, 0.01);                    
% noisy data, nu = 1%
y0 = A*x;                                        
% exact data
fprintf('Bench scanner: m = %d, n = %d\n\n', m, n);

%% (i) Tiny lambda on bench
% With lambda -> 0, A_lambda^dagger -> A^dagger = (A'A)^-1 A' because A is tall with
% independent columns. The explicit formula is formed ONLY for this check.
% Exact data y0 is used so the answers are close to x and rounding stays small.
fprintf('--- Test (i): tiny lambda ---\n');
lam_tiny = 1e-10;
xh_reg  = reg_recon(A, y0, lam_tiny);
% function under test
xh_norm = (A'*A) \ (A'*y0);                      
% own (A'A)^-1 A'y (square solve, no inverse)
xh_pinv = pinv(A) * y0;                          
% built-in pseudo-inverse (bench check only)

results(end+1) = report('reg_recon vs (A''A)^-1 A''y', relerr(xh_reg, xh_norm), 1e-4);
results(end+1) = report('reg_recon vs pinv(A)*y',      relerr(xh_reg, xh_pinv), 1e-4);
results(end+1) = report('(A''A)^-1 A''y vs pinv(A)*y', relerr(xh_norm, xh_pinv), 1e-4);
fprintf('   (for reference) recovery of x from exact data: rel. error = %.2e\n\n', ...
        relerr(xh_reg, x));

%% (ii) Both forms agree
% reg_recon takes the n-by-n branch when n <= m and the m-by-m branch when m < n.
% Test on the full bench A (n <= m) and on a wide subset of rows (m < n) so both
% branches run. The n-by-n and m-by-m formulas are formed here explicitly to compare.
fprintf('--- Test (ii): both forms agree ---\n');
lam = 0.1;

% Full A (tall): reg_recon uses the n-by-n form; also compute m-by-m form by hand
xh_n = (A'*A + lam*eye(n)) \ (A'*y);
% n-by-n form
xh_m = A' * ((A*A' + lam*eye(m)) \ y);
% m-by-m form
xh_r = reg_recon(A, y, lam);
% function under test (n-by-n branch)
results(end+1) = report('tall A: n-by-n form vs m-by-m form', relerr(xh_n, xh_m), 1e-8);
results(end+1) = report('tall A: reg_recon vs m-by-m form',   relerr(xh_r, xh_m), 1e-8);

% Wide subset (m_w < n): reg_recon uses the m-by-m form
Aw  = A(1:100, :);
% 100 x 256, wide
yw  = y(1:100);
mw  = size(Aw,1);
xh_n = (Aw'*Aw + lam*eye(n)) \ (Aw'*yw);
% n-by-n form
xh_m = Aw' * ((Aw*Aw' + lam*eye(mw)) \ yw);
% m-by-m form
xh_r = reg_recon(Aw, yw, lam);
% function under test (m-by-m branch)
results(end+1) = report('wide A: n-by-n form vs m-by-m form', relerr(xh_n, xh_m), 1e-8);
results(end+1) = report('wide A: reg_recon vs n-by-n form',   relerr(xh_r, xh_n), 1e-8);

% Same thing as a push-through identity: (A'A + lam I) A' = A'(AA' + lam I)
lhs = (A'*A + lam*eye(n)) * A';
rhs = A' * (A*A' + lam*eye(m));
results(end+1) = report('push-through identity (checkpoint e)', ...
                        norm(lhs - rhs, 'fro')/norm(lhs, 'fro'), 1e-10);

% Extra: multiple right-hand sides and sparse input should give the same answer
Y2   = [y, y0];
Xmat = reg_recon(A, Y2, lam);
results(end+1) = report('multi-column y matches column-by-column', ...
        relerr(Xmat, [reg_recon(A,y,lam), reg_recon(A,y0,lam)]), 1e-10);
results(end+1) = report('sparse(A) matches full A', ...
        relerr(reg_recon(sparse(A), y, lam), reg_recon(A, y, lam)), 1e-8);
fprintf('\n');

%% (iii) PSF columns
% R = A_lambda^dagger A = (A'A + lam I)^-1 A'A, formed explicitly (bench only, via a
% square solve). Column j of R is the PSF at pixel j and must equal
% reg_recon(A, A(:,j), lam), i.e. the reconstruction of the point-source data A e_j.
fprintf('--- Test (iii): PSF columns ---\n');
lam = 1;
G = A'*A;
R = (G + lam*eye(n)) \ G;
% explicit R (n-by-n)

jc = 8 + (8-1)*p;
% center pixel (row 8, col 8), k = i + (j-1)p
jk = 1;
% corner pixel (row 1, col 1)
je = 1 + (8-1)*p;
% mid-top-edge pixel (row 1, col 8)
names = {'center', 'corner', 'top edge'};
cols  = [jc, jk, je];
for t = 1:numel(cols)
    j   = cols(t);
    psf = reg_recon(A, A(:,j), lam);
    % function under test
    results(end+1) = report(sprintf('PSF at %s pixel (j=%d) vs R(:,j)', names{t}, j), ...
                            relerr(psf, R(:,j)), 1e-8);
end

% Whole matrix at once: reg_recon(A, A, lam) should be R
results(end+1) = report('reg_recon(A, A, lam) vs full R', relerr(reg_recon(A, A, lam), R), 1e-8);
% Sanity: PSF of a center pixel peaks near itself, and R has peak <= 1 on its diagonal
psf = R(:, jc);
[~, kmax] = max(psf);
fprintf('   center PSF: peak R_jj = %.3f, max at pixel %d (j = %d)\n', R(jc,jc), kmax, jc);
results(end+1) = report('center PSF peak is at the center pixel (1 = PASS)', double(kmax ~= jc), 0.5);
fprintf('\n');

%% Reporting
fprintf('=== SUMMARY: %d of %d tests passed ===\n', sum(results), numel(results));
if all(results)
    disp('ALL reg_recon TESTS PASSED');
else
    disp('SOME TESTS FAILED - see FAIL lines above');
end
end

function e = relerr(a, b)
% Relative difference ||a - b|| / ||b||  (own copy so this file is self-contained)
e = norm(a - b, 'fro') / norm(b, 'fro');
end

function ok = report(name, err, tol)
% Print one test with its error, tolerance and PASS/FAIL; return 1 for PASS, 0 for FAIL.
ok = err < tol;
if ok, tag = 'PASS'; else, tag = 'FAIL'; end
fprintf('   [%s] %-48s err = %.2e  (tol %.0e)\n', tag, name, err, tol);
end
