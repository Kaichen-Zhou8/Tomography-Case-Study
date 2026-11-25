function test_part1_functions()
% TEST_PART1_FUNCTIONS  Hand-checkable tests for C01-C03 plus the reference-matrix check.
%   Output goes in the published results.
%   PROVIDED DATA: Aref.A (last test), make_phantom (phantom stacking test)

%% Test 1 - make_geometry on a tiny case (p = 2 or 3, q = 1 or 2)
% TODO: compare P, m, side labels with values worked out by hand.

%% Test 2 - make_forward on ONE measurement
% TODO: pick one ray and one pixel with a hand-computed distance; check A_ij.
% TODO: check tau clamping on a pixel beyond a segment end (closest point = endpoint).
% TODO: check A_ij = 1 for a pixel center exactly on the ray.

%% Test 3 - measure
% TODO: nu = 0 gives v = 0; for nu > 0, rms(v)/rms(A x) is close to nu.

%% Test 4 - reference matrix
% TODO: bench, w = 0.8 px: norm(A - Aref.A, 'fro') < 1e-8 using load_reference_matrix.

%% Test 5 - phantom stacking convention
% TODO: X = get_phantom(16,'shepp'); reshape(X(:),16,16) equals X; check a known pixel index k = i + (j-1)p.
end
