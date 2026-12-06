% RUN_E3_PENALTY_CLINICAL  Experiment E3 repeated at clinical size (blurry w).   Task: C13
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R05 BEFORE running.
%   Prediction: (write your 1-2 sentences here before running)

clear; clc;
setup_project;    % project folders on the path
rng(1);      % repeatable published output

%% Setup
p  = 64;  nu = 0.01;  % clinical size, 1% noise
x  = make_phantom(p);  x = x(:); % make_phantom takes only p
[P,Q,D,~] = make_geometry(64,32);   % clinical geometry (m = 6144)
lams   = 10.^(-3:3);  nL = numel(lams);  % 1e-3 ... 1e3, decades
widths = [3.0 0.75];  % blurry first (required), then sharp
tags   = {'blurry','sharp'};
nd     = 2;    % noise draws; raise toward 5 once it runs
best   = struct();    % stores best lambdas for later scripts

%% Sweep and split
for k = 1:2  % loop over blurry / sharp
    A  = make_forward(P,Q,D,widths(k)/p); % sparse A, entries < 1e-6 zeroed
    y0 = A*x; % exact data
    err = zeros(nL,1); blur = zeros(nL,1); noise = zeros(nL,1); resid = zeros(nL,1);
    for i = 1:nL  % loop over lambda values
        e = zeros(nd,1); nz = zeros(nd,1); rs = zeros(nd,1);
        for d = 1:nd   % loop over noise draws
            [y,v] = measure(A,x,nu);
            xh    = reg_recon(A,y,lams(i));  % one square solve
            e(d)  = norm(xh - x)/norm(x);   % total relative error
            nz(d) = norm(reg_recon(A,v,lams(i)))/norm(x);  % noise part
            rs(d) = norm(A*xh - y);   % residual
        end
        err(i) = mean(e);  noise(i) = mean(nz);  resid(i) = mean(rs);
        blur(i) = norm(reg_recon(A,y0,lams(i)) - x)/norm(x); % blur part (exact data)
    end

    [~,ib] = min(err);    % lambda minimizing true error
    vnorm  = nu*norm(y0);     % expected ||v||
    idisc  = find(resid <= vnorm, 1, 'last');  % discrepancy-rule lambda
    if isempty(idisc), idisc = 1; end

    best.(tags{k}).lambda_true = lams(ib);
    best.(tags{k}).lambda_disc = lams(idisc);
    best.(tags{k}).lams = lams;  best.(tags{k}).err = err;
    fprintf('%s: best lambda = %g (err %.3f); discrepancy lambda = %g (err %.3f)\n', ...
        tags{k}, lams(ib), err(ib), lams(idisc), err(idisc));

    figure;   % U-curve
    loglog(lams, err, 'o-'); grid on;
    xlabel('\lambda'); ylabel('relative error');
    title(['Clinical U-curve, ' tags{k}]);

    figure;   % blur / noise split
    loglog(lams, blur, 'o-', lams, noise, 's-'); grid on;
    legend('blur','noise','Location','best');
    xlabel('\lambda'); ylabel('relative size');
    title(['Clinical blur / noise split, ' tags{k}]);
end

%% Save best lambda
% best.sharp.lambda_true is the lambda for E5; both are saved for E5-E8 scripts.
save(fullfile(fileparts(mfilename('fullpath')), 'best_lambda_clinical.mat'), 'best');
disp('Saved best_lambda_clinical.mat');