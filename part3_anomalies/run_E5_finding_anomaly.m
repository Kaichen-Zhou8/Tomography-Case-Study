% RUN_E5_FINDING_ANOMALY  Experiment E5 (clinical, sharp w, nu = 0.01).   Task: C17

clear; clc;
setup_project;
rng(1);    % repeatable published output

%% Setup
p = 64;  nu = 0.01;  r = 3;  a = 0.1;  % lesion: radius 3 px, contrast 0.1
X0 = make_phantom(p);   % healthy phantom (make_phantom takes only p)

% Brain region from the phantom's own values: most common nonzero level = brain interior
vals  = X0(X0 > 0);
v0    = mode(round(vals, 3));
brain = abs(X0(:) - v0) < 0.02;  % excludes skull, ventricles, small features

% All lesion centers whose whole disk lies inside the brain 
[dx,dy] = meshgrid(-ceil(r):ceil(r)); 
kern = double(dx.^2 + dy.^2 <= r^2);  % disk footprint in pixels
B    = reshape(brain, p, p);
cnt  = conv2(double(B), kern, 'same');  % brain pixels under the disk at each center
fits = (cnt == sum(kern(:)));  % disk entirely inside brain
[ii,jj] = find(fits);
assert(~isempty(ii), 'No valid lesion center: raise the 0.02 tolerance (try 0.05)');

% Pick the valid center nearest a target location (state this rule in the report)
target = [0.62 0.50]; % desired (x,y) in the unit square
xc = (jj - 0.5)/p;  yc = 1 - (ii - 0.5)/p; % pixel centers, same convention as make_geometry
[~,k] = min((xc - target(1)).^2 + (yc - target(2)).^2);
c = [xc(k) yc(k)];
fprintf('Brain level v0 = %.3f, lesion center c = [%.3f %.3f]\n', v0, c);

X1 = add_anomaly(X0, c, r, a);   % x1 = x0 + delta
x1 = X1(:);
delta = x1 - X0(:);  % anomaly vector (a on the disk)
bgmask = brain & (delta == 0);   % brain tissue outside the lesion

% Check the mask and lesion position

figure;
subplot(1,2,1); imagesc(reshape(brain,p,p)); axis image off; colormap gray; title('brain mask');
subplot(1,2,2); imagesc(X1);                 axis image off; colormap gray; title('x_1 (with lesion)');

[P,Q,D,~] = make_geometry(64,32); % clinical geometry (m = 6144)
A  = make_forward(P,Q,D,0.75/p);  % sparse, sharp w = 0.75 px

% Best lambda from E3 (saved by run_E3_penalty_clinical)
S = load(fullfile(fileparts(mfilename('fullpath')),'..','part2_inversion','best_lambda_clinical.mat'));
lam_best = S.best.sharp.lambda_true;
fprintf('Best lambda (E3, sharp) = %g\n', lam_best);

%% Three-panel figure
[y1,~] = measure(A, x1, nu);   % noisy patient data y1 = A x1 + v
xh   = reg_recon(A, y1, lam_best);  % reconstruction at best lambda
Rdel = reg_recon(A, A*delta, lam_best); % lesion's own image R*delta (exact data)

figure;
ax1 = subplot(1,3,1); imagesc(X1);
axis image off; colormap gray; cb1 = colorbar;
title(ax1, 'Patient x_1', 'FontSize', 16);
set(ax1, 'FontSize', 14); set(cb1, 'FontSize', 14);

ax2 = subplot(1,3,2); imagesc(reshape(xh,p,p));
axis image off; cb2 = colorbar;
title(ax2, sprintf('Reconstruction, \\lambda = %g', lam_best), 'FontSize', 16);
set(ax2, 'FontSize', 14); set(cb2, 'FontSize', 14);

ax3 = subplot(1,3,3); imagesc(reshape(Rdel,p,p));
axis image off; cb3 = colorbar;
title(ax3, 'R\delta (lesion image)', 'FontSize', 16);
set(ax3, 'FontSize', 14); set(cb3, 'FontSize', 14);

exportgraphics(gcf, 'anomaly.pdf', 'ContentType', 'vector');


%% Table over lambda
lams  = [0.1 1 10 100 1000]; % set lams = 10 for a quick first test
y1ref = A*x1;    % noise reference = whole-patient data (Sec. B.1)
CRv = zeros(size(lams));  SGv = zeros(size(lams));  CNv = zeros(size(lams));
fprintf('%-8s %-8s %-10s %-8s\n','lambda','CR','sigma_bg','CNR');
for i = 1:numel(lams) % loop over lambdas 
    [CRv(i),SGv(i),CNv(i)] = detectability(A, lams(i), delta, nu, bgmask, y1ref);
    fprintf('%-8g %-8.3f %-10.4g %-8.2f\n', lams(i), CRv(i), SGv(i), CNv(i));
end

%% Prediction check
[~,iC] = max(CNv);
fprintf('CNR is maximized at lambda = %g; error-minimizing lambda (E3) = %g\n', lams(iC), lam_best);
% CNR counts noise sigmas of the peak only: it says
% nothing about the lesion's shape, size or position, how blurred it is, or whether noise
% or a real structure could be mistaken for it. A high CNR can still be a blurred, shrunken picture.

save(fullfile(fileparts(mfilename('fullpath')),'E5_results.mat'),'lams','CRv','SGv','CNv','c','lam_best');