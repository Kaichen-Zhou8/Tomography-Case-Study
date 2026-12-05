function test_part3_anomaly_tools()
% TEST_PART3_ANOMALY_TOOLS  Tests for C15 and C16.   PROVIDED DATA: none needed
%% add_anomaly
% TODO: pixel count close to pi*r^2; tiny r gives exactly one pixel; contrast equals a on the disk.
p  = 64;  X0 = zeros(p);                         % blank image makes the disk easy to see
a  = 0.1;

% (a) pixel count is about pi*r^2
r  = 5;
X1 = add_anomaly(X0, [0.5 0.5], r, a);
cnt = nnz(X1 - X0);                              % number of pixels changed
fprintf('pixel count = %d, pi*r^2 = %.1f\n', cnt, pi*r^2);
assert(abs(cnt - pi*r^2) < 0.1*pi*r^2, 'Pixel count not close to pi r^2');

% (b) tiny r gives exactly one pixel, even off a pixel center
X1 = add_anomaly(X0, [0.3 0.7], 1e-6, a);
assert(nnz(X1 - X0) == 1, 'Tiny r should give one pixel');

% (c) contrast equals a on the disk and 0 elsewhere; works on a nonzero X0 too
X0b = make_phantom(p);
X1  = add_anomaly(X0b, [0.5 0.5], 3, a);
dlt = X1 - X0b;
assert(all(abs(dlt(dlt ~= 0) - a) < 1e-12), 'Contrast on disk must equal a');
disp('C15 tests passed');


%% C16 test: one-pixel anomaly, CR = R_jj  (bench, sharp, lambda = 1)
p = 16;  lam = 1;  nu = 0.01;
[P,Q,D,~] = make_geometry(p,12);
A  = make_forward(P,Q,D,0.8/p);
delta = reshape(add_anomaly(zeros(p), [0.3 0.7], 1e-6, 1), [], 1);
j  = find(delta);
bg = true(p^2,1);  bg(j) = false;
rng(1);
[CR, sig, CNR] = detectability(A, lam, delta, nu, bg);
R  = reg_recon(A, A, lam);                       % R = A_lambda^dagger * A, formed explicitly
fprintf('CR = %.6f, R_jj = %.6f, max(R(:,j)) = %.6f\n', CR, R(j,j), max(R(:,j)));
assert(abs(CR - R(j,j)) < 1e-8, 'C16: CR should equal R_jj');
disp('C16 test passed');
%% detectability
% TODO: one-pixel anomaly at pixel j: CR equals R_jj (from the explicit R on bench).
% TODO: doubling a leaves CR and sig unchanged and doubles CNR.
end
