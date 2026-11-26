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
%% detectability
% TODO: one-pixel anomaly at pixel j: CR equals R_jj (from the explicit R on bench).
% TODO: doubling a leaves CR and sig unchanged and doubles CNR.
end
