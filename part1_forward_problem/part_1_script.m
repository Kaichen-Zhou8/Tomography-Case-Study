% RUN_PART1_READING_A  Part I results script (publish this).
% Tasks: C04, C05, C06     Report: Section B.3 deliverables
% PROVIDED DATA: make_phantom for section 5; everything else needs only A.
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_project.m'));
%% Part I - Setup
% Building geometry and A for Bench (sharp 0.8 px, blurry 2 px) and Clinical (sharp 0.75, blurry 3).
%bench=make_geometry(16, 12); % p = 16, q = 12
[P,Q,D,side] = make_geometry(16, 12);
bench = struct('P',P, 'Q',Q, 'D',D, 'side',side, 'p',16, 'q',12);
% Contents are [P, Q, D, side] for a geometry, access with bench.P, bench.Q, etc.
%16*16 = 256 pixels, 12*4 = 48 sources, 48 detectors, 6*12^2 = 864 measurements
%clinical=make_geometry(64, 32); % p = 64, q = 32
[P,Q,D,side] = make_geometry(64, 32);
clinical = struct('P',P, 'Q',Q, 'D',D, 'side',side, 'p',64, 'q',32);

%64*64 = 4096 pixels, 24*4 = 96 sources, 96 detectors, 6*24^2 = 3456 measurements
plot_geometry(bench); % plot the bench geometry
plot_geometry(clinical, 1:10); % plot first 10 measurements of clinical geometry
%% 1. Clinical sensitivity maps (rows of A)  [C05]
p = clinical.p;
P = clinical.P; Q = clinical.Q; D = clinical.D;
m = size(Q,1);
%Build A for both of the widths, dividing by p
A_sharp = make_forward(P, Q, D, 0.75/p);
A_blurry = make_forward(P, Q, D, 3.00/p);

%Picking four rays(will use the same row and sharp and blurry for most accuracy)
U = D - Q;
len = vecnorm(U, 2, 2); %vecnorm is what i found to calculate the euclidian norm
mid = (Q+D)/2; %midpoint formula
short = len <prctile(len, 25); %find data points in len below 25th percebntile
long = len> prctile(len,90); %will find data points in array name len that will find data points above 90th percentile
pick = @(mask, pt) subsetmin(mask, vecnorm(mid - pt, 2, 2));
i1 = pick(short, [0,0]);
i2 = pick(short,[1,1]); %long ray through center
distc = abs(U(:,1).*(0.5 - Q(:,2)) - U(:,2).*(0.5 - Q(:,1))) ./ len;
distc(~long) = inf;
[~, i3] = min(distc);                             % long ray through the center
i4 = pick(long, [0.25 0.75]);                     % long ray off-center 
rows = [i1 i2 i3 i4];
names = {'short, near corner', 'short, opposite corner'
         'long, through center', 'long, off-center'};
    
map = @(A,i) reshape(full(A(i,:)), p,p);
figure;                                              % sharp figure
for k = 1:4                                          % loop over 4 panels (not pixels)
    subplot(1,4,k);                                  % panel k of 4
    imagesc(map(A_sharp, rows(k)));                  % row of A as a 64-by-64 image
    axis image off;                                  % square pixels, hide axes
    colormap gray;                                   % grayscale
    clim([0 1]);                                     % color map minumum
    title(names{k});                                 % which ray this is
end
sgtitle('Clinical sensitivity maps: sharp, w = 0.75 px');

figure;                                              % blurry figure
for k = 1:4
    subplot(1,4,k);
    imagesc(map(A_blurry, rows(k)));                 % same four rays, blurry A
    axis image off;
    colormap gray;
    clim([0 1]);                                     % same scale as the sharp figure
    title(names{k});
end
sgtitle('Clinical sensitivity maps: blurry, w = 3 px')


% TODO: for sharp and blurry w, show four rows each as p-by-p images:
%       a short ray near a corner and a long ray through the center (+2 more of your choice).
% TODO: use a common color scale when comparing sharp vs blurry.

%% 2. Clinical coverage map (A' * 1)  [C05]
% TODO: image of the coverage map for sharp and blurry.

cov_sharp  = reshape(A_sharp'  * ones(m,1), p, p);   % total sensitivity of the scan to each pixel
cov_blurry = reshape(A_blurry' * ones(m,1), p, p);   % same for blurry
cmax = max([cov_sharp(:); cov_blurry(:)]);           % one shared upper color limit

figure;
subplot(1,2,1);
imagesc(cov_sharp);                                  % coverage image, sharp
axis image off; colormap gray; clim([0 cmax]);       % shared scale for fair comparison
title('Coverage, sharp'); colorbar;
subplot(1,2,2);
imagesc(cov_blurry);                                 % coverage image, blurry
axis image off; colormap gray; clim([0 cmax]);       % same scale
title('Coverage, blurry'); colorbar;
sgtitle('Clinical coverage map A^T 1');

%% 3. Bench point-source responses (columns of A)  [C06]
% TODO: plot A*e_j for a center pixel and a corner pixel, sharp and blurry.
pb = bench.p;
Ab_sharp = make_forward(bench.P, bench.Q, bench.D, 0.8/pb);
Ab_blur = make_forward(bench.P, bench.Q, bench.D, 2.0/pb);
mb = size(Ab_sharp,1);
kc = 8+(8-1)*pb;
kk = 1;
%%%%%%%%
figure;
subplot(2,2,1); plot(Ab_sharp(:,kc)); title('Sharp center pixel'); xlabel('measurement i'); ylabel('A e_j');
subplot(2,2,2); plot(Ab_sharp(:,kk)); title('Sharp corner pixel'); xlabel('measurement i'); 
subplot(2,2,3); plot(Ab_blur(:,kc)); title('Blurry center pixel'); xlabel('measurement i'); ylabel('A e_j');
subplot(2,2,4); plot(Ab_blur(:,kk)); title('Blurry corner pixel'); xlabel('measurement i'); 
sgtitle('Bench point responses A e_j') %%%%REVIEW

%Y lims match so sharp and blury compare
ax = findall(gcf, 'Type','axes'); set(ax, 'YLim', [0 1]);
fprintf('Rays touching center pixel (A>0.5): sharp %d, blurry %d\n', ...
        nnz(Ab_sharp(:,kc) > 0.5), nnz(Ab_blur(:,kc) > 0.5));


%% 4. Bench overlap: mean cosine of angle between rows  [C06]
% TODO: normalize rows, form the Gram matrix, average over i ~= k WITHOUT loops.
% TODO: report for sharp and blurry; write one sentence on what a large mean
%       cos(theta) says about new information per extra measurement.
meancos = @(A) (sum(sum((A./vecnorm(A,2,2)) * (A./vecnorm(A,2,2))')) ...
- size(A,1)) / (size(A,1)^2 - size(A,1));
 %(A./vecnorm(A,2,2)) has unit rows, so the diagonal of the Gram matrix is all 1s,
% and its trace equals m. Subtract m, divide by the number of pairs i === k.
mc_sharp = meancos(Ab_sharp);
mc_blur  = meancos(Ab_blur);
fprintf('Mean cos(theta_ik), i~=k:  sharp = %.4f,  blurry = %.4f\n', mc_sharp, mc_blur);
  %a large mean cos(theta) means rows look at nearly the same pixels,
% so each extra measurement adds little new information (the rows are nearly redundant).

%% 5. Phantom at p = 16 and p = 64  [C04] [phantom]
% TODO: get_phantom(16,'shepp'), get_phantom(64,'shepp'); show both.
% TODO: confirm x = X(:) ordering with a reshape round-trip test.
% TODO: note what only p = 64 reveals (small low-contrast features).
% TODO (optional): repeat with 'brain'.
%% C04: Shepp-Logan phantom at p = 16 and p = 64
figure;                                              % new figure, captured by publish
subplot(1,2,1);                                      % left panel: bench size
imagesc(make_phantom(16, 'shepp'));                   % show the 16-by-16 phantom.    Removed Shepp - Bradley
axis image; colormap gray; colorbar;                 % square pixels, grayscale, intensity key
title('Shepp-Logan, p = 16');
subplot(1,2,2);                                      % right panel: clinical size
imagesc(make_phantom(64, 'shepp'));                   % show the 64-by-64 phantom
axis image; colormap gray; colorbar;
title('Shepp-Logan, p = 64');    %Works when the code is ran as a section (generates 2 graphs on matlab) - Bradley



%%Functions: C05

function i = subsetmin(mask, d)
    idx = find(mask);              % row numbers of the rays allowed by the mask
    [~, k] = min(d(idx));          % position of the closest one among them
    i = idx(k);                    % convert back to a row number of A
end