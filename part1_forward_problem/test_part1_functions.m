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

%% Test 5 - phantom stacking convention
%% Test 5 - phantom stacking convention
% Goal: confirm x = X(:) matches k = i + (j-1)p, and reshape(x,p,p) recovers X.

p = 16;                                          % bench image size #1 from task sheet 16 c04, tests confirmed to work for p = 16 and p =64
X = make_phantom(p);                     % p-by-p phantom image (make_phantom only takes 1 arguement, so i had to remove shepp,- Bradley)
x = X(:);                                        % stack columns into an n-by-1 vector, n = p^2

assert(isequal(size(x), [p^2, 1]), ...           % check x is a single column of length n
       'x must be n-by-1');

assert(isequal(reshape(x,p,p), X), ...           % unstack x back to p-by-p and compare with X
       'reshape(x,p,p) must recover X');

i = 5; j = 9;                                    % pick a pixel: row 5 from the top, column 9 from the left
k = i + (j-1)*p;                                 % its position in the stacked vector (column-major)
assert(x(k) == X(i,j), ...                       % the stacked entry must equal the image pixel
       'Stacking index k = i+(j-1)p failed');

[P,~,~,~] = make_geometry(p,12);                 % pixel centers from your C01 function (q is irrelevant here)
assert(abs(P(k,1) - (j-0.5)/p) < 1e-12, ...      % x-coordinate of center: (j - 1/2)/p
       'P x-coordinate mismatch');
assert(abs(P(k,2) - (1-(i-0.5)/p)) < 1e-12, ... % y-coordinate of center: 1 - (i - 1/2)/p
       'P y-coordinate mismatch');

disp('Test 5 passed: stacking convention verified');   % all checks passed
end
