% RUN_Q1_MODEL_MISMATCH  Q1: data from a true w 30% larger than the w used to invert.   Task: C25
clear; clc;
setup_project;
rng(1);

p = 16;  nu = 0.01;  nd = 5;   % bench size, 1% noise, draws
x = make_phantom(p);  x = x(:);
[P,Q,D,~] = make_geometry(16,12);
lams   = 10.^(-3:3);  nL = numel(lams);
widths = [0.8 2.0];  tags = {'sharp','blurry'};
errM = zeros(nL,2);  errX = zeros(nL,2);  % matched / mismatched error, per width
bestM = zeros(1,2);  bestX = zeros(1,2);

for k = 1:2   % loop over sharp / blurry
    Am = make_forward(P,Q,D,widths(k)/p); % model used to invert
    At = make_forward(P,Q,D,1.3*widths(k)/p);  % true scanner: w 30% larger
    for i = 1:nL   % loop over lambda
        eM = zeros(nd,1);  eX = zeros(nd,1);
        for d = 1:nd  % loop over noise draws
            [yM,~] = measure(Am, x, nu);  % matched data: y = Am x + v
            [yX,~] = measure(At, x, nu);  % mismatched data: y = At x + v
            eM(d) = norm(reg_recon(Am,yM,lams(i)) - x)/norm(x);
            eX(d) = norm(reg_recon(Am,yX,lams(i)) - x)/norm(x);
        end
        errM(i,k) = mean(eM);  errX(i,k) = mean(eX);
    end
    [~,a1] = min(errM(:,k));  [~,a2] = min(errX(:,k));
    bestM(k) = lams(a1);  bestX(k) = lams(a2);
end

%% Table
fprintf('%-8s %-12s %-12s %-12s %-12s\n','w','best lam (M)','err (M)','best lam (X)','err (X)');
for k = 1:2
    fprintf('%-8s %-12g %-12.3f %-12g %-12.3f\n', tags{k}, bestM(k), min(errM(:,k)), ...
            bestX(k), min(errX(:,k)));
end

%% Figure: error vs lambda, matched vs mismatched
figure;
for k = 1:2
    subplot(1,2,k);
    loglog(lams, errM(:,k), 'o-', lams, errX(:,k), 's-'); grid on;
    legend('matched','mismatched (true w +30%)','Location','best');
    xlabel('\lambda'); ylabel('relative error'); title(tags{k});
end

%% Reconstructions at each case's best lambda (look for artifacts)
figure;
for k = 1:2
    Am = make_forward(P,Q,D,widths(k)/p);
    At = make_forward(P,Q,D,1.3*widths(k)/p); %%%30% the width increase, thats the whole point of the disccusion part, width is 30% greater, and we can see the results show it when you run the figure and generate the graph
    [yM,~] = measure(Am,x,nu);  [yX,~] = measure(At,x,nu);
    subplot(2,3,(k-1)*3+1); imagesc(reshape(x,p,p)); axis image off; colormap gray; title(['truth, ' tags{k}]);
    subplot(2,3,(k-1)*3+2); imagesc(reshape(reg_recon(Am,yM,bestM(k)),p,p)); axis image off; title('matched');
    subplot(2,3,(k-1)*3+3); imagesc(reshape(reg_recon(Am,yX,bestX(k)),p,p)); axis image off; title('mismatched');
end