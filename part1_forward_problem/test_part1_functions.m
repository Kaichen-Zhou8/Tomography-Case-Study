function test_part1_functions()
% TEST_PART1_FUNCTIONS  Hand-checkable tests for C01-C03 plus the reference-matrix check.
%   Output goes in the published results.
%   PROVIDED DATA: Aref.A (last test), make_phantom (phantom stacking test)

%% Test 1 - make_geometry on a tiny case (p = 2 or 3, q = 1 or 2)
p = 2;
[P,Q,D] = make_geometry(p,1);

% Pixel centers are stacked column-wise, with image y increasing upward.
P_expected = [0.25 0.75; 0.25 0.25; 0.75 0.75; 0.75 0.25];
assert(isequal(size(P),[p^2 2]) && norm(P-P_expected,'fro') < 1e-12, ...
       'Pixel centers or their stacking order are incorrect');
assert(size(Q,2) == 2 && isequal(size(D),size(Q)) && ...
       all(isfinite(Q(:))) && all(isfinite(D(:))), ...
       'Ray geometry has invalid dimensions or values');
assert(~isempty(Q), 'Geometry must contain at least one ray');
disp('Test 1 passed');

%% Test 2 - make_forward on ONE measurement
% A pixel center on the ray segment has zero distance and therefore weight 1.
A = make_forward([0.5 0.5], [0 0.5], [1 0], 0.5);
assert(abs(A(1,1)-1) < 1e-12, ...
       'A pixel center on the ray should have weight 1');

% These centers are both 0.5 units from the segment [0,1] x {0.5}.
% The first is beyond the endpoint, so this also checks endpoint clamping.
P_test = [1.5 0.5; 1 1];
A = make_forward(P_test, [0 0.5], [1 0], 0.5);
assert(abs(A(1,1)-A(1,2)) < 1e-12, ...
       'Distance to a segment endpoint was not clamped correctly');
%% Test 3 - measure
rng(1);    % fixed seed so the published output is repeatable
[Pb,Qb,Db,~] = make_geometry(16,12);   % bench geometry (m = 864, n = 256)
Ab = make_forward(Pb, Qb, Db, 0.8/16); % bench scanner, w = 0.8 px in unit-square units
x  = make_phantom(16);                       
x  = x(:); % stack into an n-by-1 vector
y_exact = Ab*x;  % noise-free reference

[y, v] = measure(Ab, x, 0);                  % nu = 0: exact data
assert(norm(v) == 0 && norm(y - y_exact) == 0, 'nu = 0 should give v = 0');

nu = 0.01;  % 1% relative noise
[y, v] = measure(Ab, x, nu);  % noisy data
ratio = norm(v)/norm(y_exact);   % equals rms(v)/rms(Ax), both have m entries
fprintf('rms(v)/rms(Ax) = %.4f (nu = %.4f)\n', ratio, nu);
assert(abs(ratio - nu) < 0.2*nu, 'Noise level not close to nu');
disp('Test 3 passed');
%% Test 4 - reference matrix
Aref = load_reference_matrix();
assert(norm(Ab - Aref.A, 'fro') < 1e-8, ...
       'Forward matrix does not match the reference matrix');
disp('Test 4 passed');

%% Test 5 - phantom stacking convention
% Goal: confirm x = X(:) matches k = i + (j-1)p, and reshape(x,p,p) recovers X.

p = 16;   % bench image size #1 from task sheet 16 c04, tests confirmed to work for p = 16 and p =64
X = make_phantom(p);  % p-by-p phantom image (make_phantom only takes 1 arguement, so i had to remove shepp,- Bradley)
x = X(:);   % stack columns into an n-by-1 vector, n = p^2

assert(isequal(size(x), [p^2, 1]), ... % check x is a single column of length n
       'x must be n-by-1');

assert(isequal(reshape(x,p,p), X), ... % unstack x back to p-by-p and compare with X
       'reshape(x,p,p) must recover X');

i = 5; j = 9;    % pick a pixel: row 5 from the top, column 9 from the left
k = i + (j-1)*p;  % its position in the stacked vector (column-major)
assert(x(k) == X(i,j), ...    % the stacked entry must equal the image pixel
       'Stacking index k = i+(j-1)p failed');

[P,~,~,~] = make_geometry(p,12);                 
assert(abs(P(k,1) - (j-0.5)/p) < 1e-12, ...  % x-coordinate of center: (j - 1/2)/p
       'P x-coordinate mismatch');
assert(abs(P(k,2) - (1-(i-0.5)/p)) < 1e-12, ... % y-coordinate of center: 1 - (i - 1/2)/p
       'P y-coordinate mismatch');

disp('Test 5 passed: stacking convention verified');   % all checks passed
end
