function test_part1_functions()


%% Test 1 - measure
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
disp('Test 1 passed');

%% Test 2 - phantom stacking convention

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

disp('Test 2 passed: stacking convention verified');   % all checks passed
end
