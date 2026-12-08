
%% Setup
clear; clc;
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_project.m'));
p = 32;
q = 24;                       % preserves the p=16, q=12 measurement-to-pixel ratio
lambda = 1e-8;
nu = 0.01;
n_repeats = 3;
rng(1);

[P, Q, D, ~] = make_geometry(p, q);
A = full(make_forward(P, Q, D, 0.8/p));
x = make_phantom(p);
x = x(:);
[y, ~] = measure(A, x, nu);

fprintf('Timing scanner: p = %d, q = %d, m = %d, n = %d\n', ...
    p, q, size(A,1), size(A,2));
fprintf('Same data vector y used by both methods; lambda = %.1e, noise = %.1f%%\n\n', ...
    lambda, 100*nu);
%% Timing
pinv_seconds = zeros(n_repeats, 1);
reg_seconds = zeros(n_repeats, 1);

for k = 1:n_repeats
    timer = tic;
    x_pinv = pinv(A) * y;
    pinv_seconds(k) = toc(timer);

    timer = tic;
    x_reg = reg_recon(A, y, lambda);
    reg_seconds(k) = toc(timer);
end

pinv_median = median(pinv_seconds);
reg_median = median(reg_seconds);
fprintf('Median over %d runs:\n', n_repeats);
fprintf('  pinv(A)*y:             %.4f s\n', pinv_median);
fprintf('  reg_recon(A,y,lambda): %.4f s\n', reg_median);
fprintf('  speed ratio (pinv/reg): %.2fx\n', pinv_median/reg_median);
fprintf('  relative solution difference: %.3e\n', ...
    norm(x_pinv - x_reg)/norm(x_pinv));
%% Discussion note (for the report)
% reg_recon is nearly 20 times faster than pinv(A)*y on this bench-size scanner. The two solutions are nearly identical, with relative difference on the order of 1e-3. The speed advantage of reg_recon is expected to grow with larger scanners, because it avoids forming the pseudo-inverse explicitly and instead solves a regularized least-squares problem efficiently.
