% RUN_E2_NOISE_SCATTERING  Experiment E2 - noise vs. scattering (bench).   Task: C11
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R04 BEFORE running.
%   Prediction: (write your 1-2 sentences here before running)

clear; clc;
setup_project;                            % project folders on the path (run from top-level folder)
rng(1);                                   % repeatable published output

%% Setup
p  = 16;                                  % bench image size
x  = make_phantom(p);  x = x(:);          % your make_phantom takes only p
[P,Q,D,~] = make_geometry(16,12);         % bench geometry
m  = size(Q,1);                           % 864 measurements

widths = [0.8 2.0];                       % sharp, blurry (pixels)
tags   = {'sharp','blurry'};
nus    = [0.001 0.01 0.05];               % relative noise levels
ndraw  = 20;                              % noise draws per case

%% Table + Rule of thumb
fprintf('%-8s %-7s %-12s %-12s %-14s %-12s\n', ...
        'w','nu','mean relerr','amplif.','rule of thumb','||Ap||_F');
for k = 1:2                               % loop over widths
    A  = make_forward(P,Q,D,widths(k)/p); % w in unit-square units
    Ap = pinv(A);                         % exact A-dagger (bench only)
    nrmAp = norm(Ap,'fro');               % Frobenius norm of A-dagger
    for t = 1:numel(nus)                  % loop over noise levels
        nu   = nus(t);
        err  = zeros(ndraw,1);            % relative error per draw
        pred = zeros(ndraw,1);            % rule-of-thumb prediction per draw
        for d = 1:ndraw                   % loop over noise draws
            [y,v]   = measure(A,x,nu);
            xhat    = Ap*y;
            err(d)  = norm(xhat - x)/norm(x);                % relative error
            pred(d) = (norm(v)/sqrt(m))*nrmAp/norm(x);       % rms(v)*||A+||_F, relative
        end
        fprintf('%-8s %-7.3f %-12.3e %-12.3e %-14.3e %-12.3e\n', ...
                tags{k}, nu, mean(err), mean(err)/nu, mean(pred), nrmAp);
    end
end

%% Failed reconstruction
A  = make_forward(P,Q,D,2.0/p);           % blurry bench scanner
Ap = pinv(A);
[y,~] = measure(A,x,0.05);                % worst case: blurry, nu = 0.05
xhat = Ap*y;
figure;
subplot(1,2,1); imagesc(reshape(x,p,p));    axis image off; colormap gray; colorbar;
title('True phantom');
subplot(1,2,2); imagesc(reshape(xhat,p,p)); axis image off; colormap gray; colorbar;
title('Blurry reconstruction, v = 0.05')
fprintf('Failed recon: relative error = %.3e\n', norm(xhat - x)/norm(x));
sgtitle('Failed Reconstruction of Blurry Bench Scanner', 'FontWeight', 'bold')

%% Interpretation notes
% Why the rule holds: xhat - x = A_dagger*v, and each entry is an inner product of a row
% of A_dagger with v. For roughly random v with rms sigma, each entry has size about
% sigma*||row||, so the whole error has norm about sigma*||A_dagger||_F.
% Why large w is worse: the heavy overlap between rows of A (high mean cos(theta), C06)
% makes A nearly rank-deficient, so A_dagger has very large entries and ||A_dagger||_F
% is much bigger. The same noise is amplified far more.