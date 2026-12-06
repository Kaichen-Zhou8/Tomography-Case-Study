% RUN_E3_PENALTY_BENCH  Experiment E3 - the penalty term (bench).   Task: C12
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R05 BEFORE running.
%   Prediction: (write your 1-2 sentences here before running)

clear; clc;
setup_project;                            % project folders on the path
rng(1);                                   % repeatable published output

%% Sweep
p  = 16;  nu = 0.01;                      % bench size, 1% noise
x  = make_phantom(p);  x = x(:);          % your make_phantom takes only p
[P,Q,D,~] = make_geometry(16,12);         % bench geometry (m = 864)
lams   = 10.^(-3:3);                      % 1e-3 ... 1e3, decades
nL     = numel(lams);
widths = [0.8 2.0];  tags = {'sharp','blurry'};
nd = 5;                                   % noise draws per lambda

for k = 1:2                               % loop over sharp / blurry
    A  = make_forward(P,Q,D,widths(k)/p);
    y0 = A*x;                             % exact data
    err = zeros(nL,1); blur = zeros(nL,1); noise = zeros(nL,1); resid = zeros(nL,1);
    for i = 1:nL                          % loop over lambda values
        e = zeros(nd,1); nz = zeros(nd,1); rs = zeros(nd,1);
        for d = 1:nd                      % loop over noise draws
            [y,v] = measure(A,x,nu);
            xh    = reg_recon(A,y,lams(i));
            e(d)  = norm(xh - x)/norm(x);                    % total relative error
            nz(d) = norm(reg_recon(A,v,lams(i)))/norm(x);    % noise part ||A_lam^+ v||
            rs(d) = norm(A*xh - y);                          % residual
        end
        err(i)   = mean(e);  noise(i) = mean(nz);  resid(i) = mean(rs);
        blur(i)  = norm(reg_recon(A,y0,lams(i)) - x)/norm(x);   % blur part, exact data
    end

    figure;                               % log-axis plot of relative error
    loglog(lams, err, 'o-'); grid on;
    xlabel('\lambda'); ylabel('relative error');
    title(['E3 U-curve, ' tags{k}]);

%% Three reconstructions
    [~,ib] = min(err);                    % lambda that minimizes the true error
    sel = [1, ib, nL];                    % too small / about right / too large
    [y,~] = measure(A,x,nu);              % one noisy data set for the images
    figure;
    for s = 1:3
        subplot(1,3,s);
        imagesc(reshape(reg_recon(A,y,lams(sel(s))),p,p));
        axis image off; colormap gray; colorbar;
        title(sprintf('\\lambda = %g', lams(sel(s))));
    end
    sgtitle(['Reconstructions, ' tags{k}]);

%% Blur-noise split (use linearity)
    figure;
    loglog(lams, blur, 'o-', lams, noise, 's-'); grid on;
    legend('blur ||A_\lambda^\dagger y_0 - x||','noise ||A_\lambda^\dagger v||','Location','best');
    xlabel('\lambda'); ylabel('relative size');
    title(['Blur / noise split, ' tags{k}]);

%% Choosing lambda without knowing x
    vnorm = nu*norm(y0);                  % expected ||v|| (rms(v) = nu*rms(y0), m entries)
    idisc = find(resid <= vnorm, 1, 'last');   % largest lambda with residual <= ||v||
    if isempty(idisc), idisc = 1; end
    fprintf('%s: ||v|| ~ %.4f\n', tags{k}, vnorm);
    fprintf('%s: best lambda (true error) = %g (err %.3f); discrepancy lambda = %g (err %.3f)\n', ...
        tags{k}, lams(ib), err(ib), lams(idisc), err(idisc));
    fprintf('%s residuals: %s\n', tags{k}, mat2str(resid',3));
end