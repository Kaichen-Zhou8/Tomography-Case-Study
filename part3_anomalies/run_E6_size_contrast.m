% RUN_E6_SIZE_CONTRAST  Experiment E6 - how small, how subtle.   Task: C18
% PROVIDED DATA: make_phantom (through utils/get_phantom) for the background mask
% PREDICTION LOG: write R06 BEFORE running.
%   Prediction: (write your 1-2 sentences here before running)

clear; clc;
setup_project;
rng(1);   % repeatable published output

%% Setup
p = 64;  nu = 0.01;  lam = 10;   % clinical size, 1% noise, lambda = 10
X0 = make_phantom(p);    % make_phantom takes only p
v0    = mode(round(X0(X0 > 0), 3));  % brain level from the phantom's own values
brain = abs(X0(:) - v0) < 0.02;   % same stand-in brain mask as E5
B     = reshape(brain, p, p);
target = [0.62 0.50];   % same lesion location rule as E5
[P,Q,D,~] = make_geometry(64,32);    % clinical geometry

%% Grid
radii  = [1 2 3 5];  % lesion radius, pixels
contrs = [0.05 0.1 0.2]; % lesion contrast
widths = [0.75 3.0];  tags = {'sharp','blurry'}; % w in pixels
CNR = zeros(numel(radii), numel(contrs), 2);  % r x a x width
CRt = zeros(numel(radii), 2);  % CR per (r, width)
SGt = zeros(numel(radii), 2);   % sigma_bg per (r, width)

%% Efficiency note
% CR and sigma_bg do not depend on a, so detectability runs once per (w, r) with a unit-contrast
% lesion; CNR for each a is then CNR = a * CR / sigma_bg.
for k = 1:2  % loop over sharp / blurry
    A = make_forward(P,Q,D,widths(k)/p); % sparse A
    for i = 1:numel(radii)   % loop over radii
        r = radii(i);
        [dx,dy] = meshgrid(-ceil(r):ceil(r));
        kern = double(dx.^2 + dy.^2 <= r^2);% disk footprint in pixels
        fits = conv2(double(B), kern, 'same') == sum(kern(:)); % whole disk inside brain
        [ii,jj] = find(fits);
        assert(~isempty(ii), 'No valid center for r = %d: raise the 0.02 brain tolerance', r);
        xc = (jj - 0.5)/p;  yc = 1 - (ii - 0.5)/p;
        [~,m] = min((xc - target(1)).^2 + (yc - target(2)).^2);
        c = [xc(m) yc(m)];  % valid center nearest the target

        delta1 = reshape(add_anomaly(zeros(p), c, r, 1), [], 1);  % unit-contrast lesion
        bg     = brain & (delta1 == 0);  % brain tissue outside the lesion
        y1ref  = A*(X0(:) + 0.1*delta1);  % fixed noise reference (patient with a = 0.1)
        [CRt(i,k), SGt(i,k), ~] = detectability(A, lam, delta1, nu, bg, y1ref);
        CNR(i,:,k) = contrs * CRt(i,k) / SGt(i,k);
    end
end

%% Result table

disp('Sharp CNR:');
disp(CNR(:,:,1));

disp('Blurry CNR:');
disp(CNR(:,:,2));

disp('Contrast recovery:');
disp(CRt);

disp('Background noise:');
disp(SGt);

for k = 1:2
    fprintf('\n%s (w = %.2f px), lambda = %g\n', tags{k}, widths(k), lam);
    fprintf('CR by r:       %s\n', mat2str(CRt(:,k)',3));
    fprintf('sigma_bg by r: %s\n', mat2str(SGt(:,k)',3));
    fprintf('%-6s', 'r \ a');  fprintf('%-12g', contrs);  fprintf('\n');
    for i = 1:numel(radii)
        fprintf('%-6d', radii(i));
        for j = 1:numel(contrs)
            if CNR(i,j,k) >= 4, s = sprintf('%.1f *', CNR(i,j,k)); else, s = sprintf('%.1f', CNR(i,j,k)); end
            fprintf('%-12s', s);
        end
        fprintf('\n');
    end
    fprintf('(* = CNR >= 4)\n');
end

for k = 1:2  % smallest, faintest detectable per width
    [ri,aj] = find(CNR(:,:,k) >= 4);
    if isempty(ri)
        fprintf('%s: no lesion reaches CNR >= 4\n', tags{k});
    else
        [~,ordr] = sortrows([radii(ri)' contrs(aj)']);   % smallest r first, then faintest a
        fprintf('%s: smallest/faintest with CNR >= 4: r = %d, a = %g\n', tags{k}, ...
                radii(ri(ordr(1))), contrs(aj(ordr(1))));
    end
end

figure;      % CNR grids as images
for k = 1:2
    subplot(1,2,k); imagesc(CNR(:,:,k)); colorbar; axis image;
    set(gca,'XTick',1:3,'XTickLabel',contrs,'YTick',1:4,'YTickLabel',radii, ...
        'FontSize',18);
    xlabel('contrast a','FontSize',20);
    ylabel('radius r (px)','FontSize',20);
    title(['CNR, ' tags{k}],'FontSize',22);
end

exportgraphics(gcf, 'detectability.pdf', 'ContentType', 'vector');

%% Interpretation
% CR and sigma_bg do not depend on a (reconstruction is linear and noise is scaled by fixed
% patient data), so CNR is proportional to a. A feature narrower than the PSF is spread over
% several pixels, so its peak shrinks: CR drops as r falls below the PSF width (rho from E4),
% and the lesion fades into the noise. Blurry w has a wider PSF, so small lesions fail first there.