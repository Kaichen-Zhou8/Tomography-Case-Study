% RUN_E7_WHAT_IS_LOST  Experiment E7 - blocked side (M2) and one-sided access (M3).   Task: C20
% PROVIDED DATA: make_phantom for the error numbers; maps and PSFs need only A


clear; clc;
setup_project;
rng(1);  % repeatable published output

%% Setup
p = 64;  nu = 0.01;  lam = 1;     % clinical, sharp w, lambda = 1
[P,Q,D,side] = make_geometry(64,32);
A  = make_forward(P,Q,D,0.75/p); % sparse A, sharp w = 0.75 px
X0 = make_phantom(p);  x0 = X0(:);  % make_phantom takes only p
m  = size(A,1);
K2 = make_missing_masks('M2', side);  % top side blocked (side 2)
K3 = make_missing_masks('M3', side);  % left/bottom pairs only
Ks = {(1:m)', K2, K3};
names = {'full','M2','M3'};

%% |K| and error
fprintf('%-6s %-8s %-10s\n','case','|K|','rel. error');
for s = 1:3   % loop over scenarios
    AK = A(Ks{s},:);
    [y,~] = measure(AK, x0, nu);  % noisy data from surviving rows only
    xh = reg_recon(AK, y, lam);
    fprintf('%-6s %-8d %-10.4f\n', names{s}, numel(Ks{s}), norm(xh - x0)/norm(x0));
end

%% Recoverability maps
rm = cell(1,3);
for s = 1:3
    rm{s} = recoverability_map(A, Ks{s}, lam); % diag(R_K), n-vector
end

figure;
for s = 1:3
    subplot(1,3,s);
    imagesc(reshape(rm{s},p,p));
    axis image off;
    colormap gray;
    clim([0 1]);
    cb = colorbar;
    cb.FontSize = 16;
    title(['Recoverability, ' names{s}], 'FontSize', 16);
end

exportgraphics(gcf, 'recoverability.pdf', 'ContentType', 'vector');


%% PSFs near the missing side vs the opposite side
% k = i + (j-1)p, i = row from the top. Row 4 is near the blocked (top) side, row 61 opposite.
jn = 4  + (32-1)*p;  % near the missing (top) side
jo = 61 + (32-1)*p;  % opposite (bottom) side
pl = {'near top (missing)','opposite (bottom)'};

figure;
for s = 2:3  % M2 on the top row, M3 on the bottom row
    AK = A(Ks{s},:);
    for t = 1:2
        j = [jn jo];  j = j(t);
        psf = full(reg_recon(AK, AK(:,j), lam)); % R_K e_j
        subplot(2,2,(s-2)*2 + t);
        imagesc(reshape(psf,p,p));
        axis image off;
        colormap gray;
        cb = colorbar;
        cb.FontSize = 12;
        title(sprintf('%s, %s (R_{jj} = %.3f)', names{s}, pl{t}, psf(j)), ...
            'FontSize', 16);
    end
end

exportgraphics(gcf, 'missing_psf.pdf', 'ContentType', 'vector');

%% Anomaly placement in M2 (lambda = 10)
lam2 = 10;  r = 3;  a = 0.1;
v0    = mode(round(X0(X0 > 0),3)); % same stand-in brain mask as E5/E6
brain = abs(x0 - v0) < 0.02;
B     = reshape(brain,p,p);
[dx,dy] = meshgrid(-ceil(r):ceil(r));
kern = double(dx.^2 + dy.^2 <= r^2);
fits = conv2(double(B),kern,'same') == sum(kern(:));% whole disk inside brain
[ii,jj] = find(fits);
assert(~isempty(ii), 'No valid lesion center: raise the 0.02 brain tolerance');
xc = (jj-0.5)/p;  yc = 1-(ii-0.5)/p;
targets = [0.5 0.8; 0.5 0.5; 0.5 0.2];  % near blocked (top), middle, opposite (bottom)
labels  = {'near blocked','middle','opposite'};
AK2 = A(K2,:);
fprintf('\nM2, lambda = %g\n%-14s %-16s %-8s %-8s\n', lam2, 'location', 'center', 'CR', 'CNR');

figure;
for t = 1:3   % loop over three placements
    [~,q] = min((xc-targets(t,1)).^2 + (yc-targets(t,2)).^2);
    c = [xc(q) yc(q)];  % legal center nearest the target
    delta = reshape(add_anomaly(zeros(p), c, r, a), [], 1);
    bg    = brain & (delta == 0);
    y1ref = AK2*(x0 + delta); % noise reference = patient data, surviving rows
    [CR,~,CNR] = detectability(AK2, lam2, delta, nu, bg, y1ref);
    fprintf('%-14s [%.2f %.2f]    %-8.3f %-8.2f\n', labels{t}, c, CR, CNR);
    Rd = reg_recon(AK2, AK2*delta, lam2);  % R_K * delta
    subplot(1,3,t);
    imagesc(reshape(Rd,p,p));
    axis image off;
    colormap gray;
    cb = colorbar;
    cb.FontSize = 16;
    title(['R_K\delta, ' labels{t}], 'FontSize', 16);
end

exportgraphics(gcf, 'blocked_anomalies.pdf', 'ContentType', 'vector');


%% Explanation notes
% A_K lacks every row whose endpoint is on the top side. Pixels near the top were seen mostly by
% those rays, so with them gone nothing constrains those pixels: diag(R_K) is small there, PSFs
% there are weak and smeared, and a lesion placed there has low CR and CNR. Pixels on the
% opposite side are still crossed by many surviving rays. M3 keeps only |K| = q^2 rows (left-bottom
% pairs), so most of the image is poorly constrained except near the left and bottom corner region.