% RUN_E8_HOW_MUCH_DATA  Experiment E8 - random dropout (M1) vs blocked side (M2).   Task: C21
% PROVIDED DATA: make_phantom (through utils/get_phantom)


clear; clc;
setup_project;
rng(1);    % repeatable published output

p = 64;  nu = 0.01;  lam = 1;  % clinical, sharp w, lambda = 1
[P,Q,D,side] = make_geometry(64,32);
A  = make_forward(P,Q,D,0.75/p);  % sparse A, sharp w = 0.75 px
X0 = make_phantom(p);  x0 = X0(:);  % make_phantom takes only p
m  = size(A,1);  n = p^2; % m = 6144, n = 4096

%% M1 sweep
fs = [0 0.25 0.5 0.75 0.9];  nd = 3;  % dropout fractions, draws each
nK = zeros(1,numel(fs));  err = zeros(1,numel(fs));
fprintf('%-6s %-8s %-10s\n','f','|K|','rel. error');
for i = 1:numel(fs) % loop over fractions
    e = zeros(nd,1);  ks = zeros(nd,1);
    for d = 1:nd % loop over draws
        K  = make_missing_masks('M1', side, fs(i));
        AK = A(K,:);
        [y,~] = measure(AK, x0, nu);
        xh = reg_recon(AK, y, lam);
        e(d) = norm(xh - x0)/norm(x0);  ks(d) = numel(K);
    end
    nK(i) = mean(ks);  err(i) = mean(e);
    fprintf('%-6.2f %-8.0f %-10.4f\n', fs(i), nK(i), err(i));
end

figure; semilogy(nK, err, 'o-'); hold on; grid on;
ax = gca;
ax.FontSize = 24;
h = xline(n, '--r', '|K| = n'); % mark where A_K goes from tall to wide
h.FontSize = 24;
xlabel('|K|', 'FontSize', 32);
ylabel('relative error', 'FontSize', 32);

exportgraphics(gcf, 'dropout.pdf', 'ContentType', 'vector');


%% Tall to wide
% |K| = n = 4096 lies between f = 0.25 (|K| about 4608, tall) and f = 0.5 (about 3072, wide).
% Extra points around it to see whether the change is sharp:
fx = [0.30 0.35 0.40];  ex = zeros(size(fx));  kx = zeros(size(fx));
for i = 1:numel(fx)
    K  = make_missing_masks('M1', side, fx(i));
    AK = A(K,:);
    [y,~] = measure(AK, x0, nu);
    ex(i) = norm(reg_recon(AK,y,lam) - x0)/norm(x0);  kx(i) = numel(K);
    fprintf('f = %.2f  |K| = %d  rel. error = %.4f\n', fx(i), kx(i), ex(i));
end

figure; semilogy([nK kx], [err ex], 'o'); hold on; grid on;
xline(n, '--r', '|K| = n');
xlabel('|K|'); ylabel('relative error'); title('E8: error near |K| = n');

%% M2 vs M1 at equal |K|
K2 = make_missing_masks('M2', side); % |K| = 3072
K1 = make_missing_masks('M1', side, 1 - numel(K2)/m);
K1 = sort(K1(randperm(numel(K1), min(numel(K1), numel(K2)))));  % exactly the same |K|
fprintf('\nSame |K|: M1 = %d, M2 = %d\n', numel(K1), numel(K2));
Ks = {K1, K2};  nm = {'M1','M2'};
for s = 1:2
    AK = A(Ks{s},:);
    [y,~] = measure(AK, x0, nu);
    xh = reg_recon(AK, y, lam);
    fprintf('%s rel. error = %.4f\n', nm{s}, norm(xh - x0)/norm(x0));
end

figure;   % recoverability maps, common scale
for s = 1:2
    r = recoverability_map(A, Ks{s}, lam);
    subplot(1,2,s); imagesc(reshape(r,p,p)); axis image off; colormap gray;
    clim([0 1]); cb = colorbar; cb.FontSize = 20;
    title(['Recoverability, ' nm{s}], 'FontSize', 24);
end

exportgraphics(gcf, 'dropout_maps.pdf', 'ContentType', 'vector');

% Overlaps A_K*A_K': a random subset of 400 surviving rows keeps the Gram matrix small
ns = 400;

figure;
for s = 1:2
    idx = sort(Ks{s}(randperm(numel(Ks{s}), ns)));
    As  = full(A(idx,:));
    An  = As ./ max(vecnorm(As,2,2), eps); % unit rows
    G   = An*An';    % cos(theta_ik) between surviving rows
    subplot(1,2,s); imagesc(G); axis image off; colormap gray; clim([0 1]); colorbar;
    title(sprintf('%s: mean cos = %.3f', nm{s}, (sum(G(:))-ns)/(ns^2-ns)));
end
sgtitle('E8: overlaps of surviving rows');

% Explanation: M1 drops rows at random, so every pixel keeps some rays and diag(R_K) stays fairly
% uniform. M2 drops every ray touching the top, so pixels near the top lose their constraints
% (low recoverability) and the surviving rays overlap more. Same |K|, very different information.