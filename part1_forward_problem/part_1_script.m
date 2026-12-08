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

%shows mhow many pixels the array sees, which is revealed by the brightness, black = 0, ray never sees it. More stuff near the center, figure 4

%%FIGURE 3: Sharp rays, narrower, so it can miss more detail.
p = clinical.p;
P = clinical.P; Q = clinical.Q; D = clinical.D;
m = size(Q,1);
%Build A for both of the widths, dividing by p
A_sharp = make_forward(P, Q, D, 0.75/p); %%Line Thickness
A_blurry = make_forward(P, Q, D, 3.00/p);%%Thicker LINE

%Picking four rays(will use the same row and sharp and blurry for most accuracy)
U = D - Q; %computes the direction of every ray at once %Q is source position, D is detector
len = vecnorm(U, 2, 2); %vecnorm is what i found to calculate the euclidean norm, turns each row into a distance
mid = (Q+D)/2; %midpoint formula
short = len <prctile(len, 25); %find data points in len below 25th percentile
long = len> prctile(len,90); %will find data points in array name len that will find data points above 90th percentile
pick = @(mask, pt) subsetmin(mask, vecnorm(mid - pt, 2, 2));

distc = abs(U(:,1).*(0.5 - Q(:,2)) - U(:,2).*(0.5 - Q(:,1))) ./ len; %This is the 
% perpendicular distance from the image center (0.5, 0.5) to the infinite line through each ray, for all rays at once.
distc(~long) = inf; %Setting  distance to inf means long can never win the minimum in the next line.

i1 = pick(short, [0.1, 0.1]); % short ray near a corner (but not with only a few pixels within frame as before)

diagonal = abs(abs(U(:,1)) - abs(U(:,2))) ./ len;
[~, i2] = min(distc + diagonal); % long diagonal ray closest to the center

horizontal = abs(U(:,2)) ./ len < 0.1;
i3 = pick(horizontal, [0.5, 0.5]); % horizontal ray near the center

oblique = abs(U(:,2)) > 1.5 * abs(U(:,1));
dir2 = U(i2,:) ./ len(i2);
notSameDirection = (U * dir2') ./ len < cosd(10);
i4 = pick(long & oblique & notSameDirection, [0.1, 0.9]); % off-center oblique ray
rows = [i1 i2 i3 i4];
names = {'short corner', 'central diagonal', ...
         'horizontal', 'off-center oblique'};
    
map = @(A,i) reshape(full(A(i,:)), p, p);
t = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');

t.TileSpacing = 'none';
ax = gobjects(2,4);

for k = 1:4
    ax(1,k) = nexttile(k);
    imagesc(map(A_sharp, rows(k)))
    axis image off
    colormap gray
    clim([0 1])
    title(names{k},'FontSize',10,'FontWeight','bold')

    ax(2,k) = nexttile(k+4);
    imagesc(map(A_blurry, rows(k)))
    axis image off
    colormap gray
    clim([0 1])
end

cb = colorbar;
cb.Layout.Tile = 'east';
cb.FontSize = 14;

drawnow
label = {'(a) Sharp -- w = 0.75px', '(b) Blurry -- w = 3px'};
sgtitle('Clinical sensitivity maps', ...
    'FontSize',16,'FontWeight','bold')
for r = 1:2
    rowPos = reshape([ax(r,:).Position],4,[])';
    x = min(rowPos(:,1));
    w = max(rowPos(:,1) + rowPos(:,3)) - x;
    y = max(0.01, min(rowPos(:,2)) - 0.07);
    annotation('textbox',[x y w 0.03], 'String',label{r}, ...
        'EdgeColor','none','HorizontalAlignment','center', ...
        'FontSize',12,'FontWeight','bold');
end
% TODO: for sharp and blurry w, show four rows each as p-by-p images:
%       a short ray near a corner and a long ray through the center (+2 more of your choice).
% TODO: use a common color scale when comparing sharp vs blurry.

%% 2. Clinical coverage map (A' * 1)  [C05]
% TODO: image of the coverage map for sharp and blurry.
%Blurry is brighter because the blurry rays are wider, meaning more pixels are brighter, so the result is brighter when put side by side to the sharp one
cov_sharp  = reshape(A_sharp'  * ones(m,1), p, p); % total sensitivity of the scan to each pixel
cov_blurry = reshape(A_blurry' * ones(m,1), p, p);   % same for blurry
cmax = max([cov_sharp(:); cov_blurry(:)]);      % one shared upper color limit

figure;
subplot(1,2,1);
imagesc(cov_sharp);    % coverage image, sharp
axis image off; colormap gray; clim([0 cmax]);   % shared scale for fair comparison
title('Coverage, sharp'); colorbar;
subplot(1,2,2);
imagesc(cov_blurry);            % coverage image, blurry
axis image off; colormap gray; clim([0 cmax]);       % same scale
title('Coverage, blurry'); colorbar;
sgtitle('Clinical coverage map A^T 1', 'FontWeight', 'bold');

%% 3. Bench point-source responses (columns of A)  [C06]
% TODO: plot A*e_j for a center pixel and a corner pixel, sharp and blurry.
pb = bench.p;    % pixels per side for bench (16)
Ab_sharp = make_forward(bench.P, bench.Q, bench.D, 0.8/pb);  % bench sharp A, w = 0.8 px converted to unit-square units
Ab_blur  = make_forward(bench.P, bench.Q, bench.D, 2.0/pb);  % bench blurry A, w = 2 px converted to unit-square units
mb = size(Ab_sharp,1);    % number of measurements (864); not used later, safe to delete
kc = 8+(8-1)*pb;           % stacked index of center pixel (row 8, col 8): k = i + (j-1)p
kk = 1;             % stacked index of corner pixel (row 1, col 1), top-left

%each peak is one ray (Figure 6) %center pixels have more taller rays becuase it is captured more whereas corners have less, I = the number of measurements, 854
figure; 
subplot(2,2,1);    % top-left panel: sharp, center pixel
plot(Ab_sharp(:,kc));    % column kc of A = A*e_j: sensitivity of every measurement to the center pixel
title('Sharp center pixel');          % panel label
xlabel('measurement i'); ylabel('A e_j');    % x: measurement index, y: data produced if only this pixel absorbs
subplot(2,2,2);       % top-right panel: sharp, corner pixel
plot(Ab_sharp(:,kk));     % column 1 of A: sensitivity of every measurement to the corner pixel
title('Sharp corner pixel');
xlabel('measurement i');
subplot(2,2,3);           % bottom-left panel: blurry, center pixel
plot(Ab_blur(:,kc));        % blurry version of the center-pixel response
title('Blurry center pixel');
xlabel('measurement i'); ylabel('A e_j');
subplot(2,2,4);             % bottom-right panel: blurry, corner pixel
plot(Ab_blur(:,kk));       % blurry version of the corner-pixel response
title('Blurry corner pixel');
xlabel('measurement i');
sgtitle('Bench point responses A e_j', 'FontWeight', 'bold' ...
    );   % overall title above all four panels (semicolon added to stop console echo)
%a center pixel is seen by many more rays than a corner pixel, and increasing w widens every response so each pixel is seen by more, and more similar, measurements.
% Make the y-axis limits match so sharp and blurry can be compared directly
ax = findall(gcf, 'Type','axes');     % collect all four axes in the current figure
set(ax, 'YLim', [0 1]);          % A_ij lies in [0,1], so use that range on every panel

% Count rays that strongly "see" the center pixel (sensitivity above 0.5)
fprintf('Rays touching center pixel (A>0.5): sharp %d, blurry %d\n', ...
        nnz(Ab_sharp(:,kc) > 0.5), nnz(Ab_blur(:,kc) > 0.5));   % nnz counts true entries; blurry should be larger

%% 4. Bench overlap: mean cosine of angle between rows  [C06]
An_sharp = Ab_sharp ./ vecnorm(Ab_sharp, 2, 2);  % divide each row by its length, so every row has length 1 (sharp)
An_blur  = Ab_blur  ./ vecnorm(Ab_blur,  2, 2);  % same for blurry

G_sharp = An_sharp * An_sharp';  % Gram matrix: entry (i,k) = dot product of unit rows = cos(theta_ik)
G_blur  = An_blur  * An_blur';      % same for blurry

m4 = size(G_sharp, 1);       % number of measurements (864)
mc_sharp = (sum(G_sharp(:)) - m4) / (m4^2 - m4); % sum all entries, subtract the m4 diagonal 1s, divide by number of pairs i ~= k
mc_blur  = (sum(G_blur(:))  - m4) / (m4^2 - m4);       % same for blurry

fprintf('Mean cos(theta_ik), i~=k:  sharp = %.4f,  blurry = %.4f\n', mc_sharp, mc_blur);  % report both means

%  a large mean cos(theta) means rows look at nearly the same pixels,
% so each extra measurement adds little new information (rows are nearly redundant).

%% 4. Bench overlap: mean cosine of angle between rows  [C06]
% TODO: normalize rows, form the Gram matrix, average over i ~= k WITHOUT loops.
% TODO: report for sharp and blurry; write one sentence on what a large mean
%       cos(theta) says about new information per extra measurement.
meancos = @(A) (sum(sum((A./vecnorm(A,2,2)) * (A./vecnorm(A,2,2))'))...
- size(A,1)) / (size(A,1)^2 - size(A,1)); %%%DISTANCE %%A/vecnorm divides each row by its length %%Size dividedes by the number of off diagnol entries, which gives the average
 %(A./vecnorm(A,2,2)) has unit rows, so the diagonal of the Gram matrix is all 1s,
% and its trace equals m. Subtract m, divide by the number of pairs i === k.
%@a makes it an anoynmous function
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
figure;                        % new figure, captured by publish
subplot(1,2,1);          % left panel: bench size
imagesc(make_phantom(16, 'shepp'));         % show the 16-by-16 phantom.    Removed Shepp - Bradley
axis image; colormap gray; colorbar;    % square pixels, grayscale, intensity key
title('Shepp-Logan, p = 16');
subplot(1,2,2);                % right panel: clinical size
imagesc(make_phantom(64, 'shepp'));        % show the 64-by-64 phantom
axis image; colormap gray; colorbar;
title('Shepp-Logan, p = 64');    %Works when the code is ran as a section (generates 2 graphs on matlab) - Bradley

title('Shepp-Logan, p = 64');
sgtitle('Shepp-Logan Phantom at Two Resolutions', 'FontWeight', 'bold');

% At P=16, averaged into its neighbors (Figure 7) P=16 and P=64, # of pixels

%%Functions: C05

function i = subsetmin(mask, d)
    idx = find(mask);      % row numbers of the rays allowed by the mask
    [~, k] = min(d(idx));  % position of the closest one among them
    i = idx(k);                    % convert back to a row number of A
end