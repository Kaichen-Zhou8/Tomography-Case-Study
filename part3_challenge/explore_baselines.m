% EXPLORE_BASELINES  Challenge Step 1 - random, strongest, evenly spaced.   Task: C22
% PROVIDED DATA: make_scanner, score_design
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_project.m'));
%% Setup
% TODO: seeds 1..20+ (at least 20 scanners); D = make_scanner(seed) returns struct with A, w, q, p, side.
m=150;
rand_score=zeros(50,1);
str_score=zeros(50,1);
lin_score=zeros(50,1);
rng(127);
% Set up for mean cos calcuations later.
meancos = @(A) (sum(sum((A./vecnorm(A,2,2)) * (A./vecnorm(A,2,2))')) ...
               - size(A,1)) / (size(A,1)^2 - size(A,1));

rand_cos = zeros(size(rand_score));
str_cos  = zeros(size(str_score));
lin_cos  = zeros(size(lin_score));
for seed=50:99
    D = make_scanner(seed);
    M = size(D.A,1);
    %% Three baselines
    % Random selection
    rand_S_ind=randperm(M,m);
    % Strongest Rows of A (largest row sums)
    row_strengths=sum(D.A,2);
    [~,str_S_ind]=maxk(row_strengths,m);
    % Evenly spaced rows
    lin_S_ind=round(linspace(1,M,m));
    %% Scoring
    % TODO: J = score_design(D,S) per scanner and strategy (score_design checks exactly m distinct valid indices).
    rand_score(seed-49)=score_design(D,rand_S_ind);
    str_score(seed-49)=score_design(D,str_S_ind);
    lin_score(seed-49)=score_design(D,lin_S_ind);
    % Storing mean cos values
    rand_cos(seed-49) = meancos(full(D.A(rand_S_ind,:)));
    str_cos(seed-49)  = meancos(full(D.A(str_S_ind,:)));
    lin_cos(seed-49)  = meancos(full(D.A(lin_S_ind,:)));
end
%% Score distributions
figure;
boxplot([rand_score, str_score, lin_score], ...
        'Labels', {'Random', 'Strongest (A*1)', 'Evenly spaced'});
yline(0, '--', 'LineWidth', 3); % J = 0 means no better than random
set(gca, 'FontSize', 22);
ylabel('Score J (% error reduction vs. random)', 'FontSize', 26);
grid on;

exportgraphics(gcf, 'design_baselines.pdf', 'ContentType', 'vector');

% display mean cos values
cos_means = [mean(rand_cos), mean(str_cos), mean(lin_cos)];
figure;
bar(cos_means);
xticklabels({'Random', 'Strongest (A*1)', 'Evenly spaced'});
ylabel('Mean cos\theta_{ik} among chosen rows');
title(sprintf('Overlap of selected measurements over %d scanners, m = %d', ...
              numel(rand_cos), m));
grid on;
fprintf('Mean cos(theta):  random = %.4f,  strongest = %.4f,  evenly spaced = %.4f\n', cos_means);
% mean cos values are significantly higher when the strongest rows of A are chosen, confirming that the reason that the strongest rows strategy performs poorly is because the strongest rays are overlapping signficantly
%% Failure case
%Rebuild the scanner where "strongest" did worst and redo its three selections
[~, iw] = min(str_score);
% position of the worst strongest score
seed_w  = iw + 49;
% same offset as in the loop
D  = make_scanner(seed_w);
A  = full(D.A);
% small at bench size
M  = size(A,1);
p  = D.p;

rng(seed_w);
% repeatable random selection for this figure
rand_S_ind = randperm(M, m);
[~, str_S_ind] = maxk(sum(A,2), m);
lin_S_ind  = round(linspace(1, M, m));

fprintf('Failure case: seed %d, J_strongest = %.1f, w = %.2f px, q = %d, M = %d\n', ...
        seed_w, str_score(iw), D.w, D.q, M);
%Sensitivity maps of 8 rows chosen by "strongest" (spread over its ranking)
show = str_S_ind(round(linspace(1, m, 8)));
% 1st, ..., 150th strongest
figure;
for k = 1:8
    subplot(2,4,k);
    imagesc(reshape(A(show(k),:), p, p));
    % row of A as a p-by-p image
    axis image off; colormap gray; clim([0 1]);
    title(sprintf('row %d', show(k)), 'FontSize', 22);
end
%sgtitle('Sensitivity maps chosen by "strongest" (largest row sums)');

exportgraphics(gcf, 'failed_strategy.pdf', 'ContentType', 'vector');

% Coverage maps A_K' * 1 for the three selections, common color scale
cov_rand = reshape(A(rand_S_ind,:)' * ones(m,1), p, p);
cov_str  = reshape(A(str_S_ind,:)'  * ones(m,1), p, p);
cov_lin  = reshape(A(lin_S_ind,:)'  * ones(m,1), p, p);
cmax = max([cov_rand(:); cov_str(:); cov_lin(:)]);

figure;
subplot(1,3,1); imagesc(cov_rand); axis image off; clim([0 cmax]); colorbar;
title('Coverage: random');
subplot(1,3,2); imagesc(cov_str);  axis image off; clim([0 cmax]); colorbar;
title('Coverage: strongest');
subplot(1,3,3); imagesc(cov_lin);  axis image off; clim([0 cmax]); colorbar;
title('Coverage: evenly spaced');
colormap gray;


%sgtitle(sprintf('Coverage maps A_K^T 1, seed %d, m = %d', seed_w, m));

%fraction of nearly unseen pixels
thr = 0.1 * cmax;                             
%"nearly unseen" = below 10% of the max coverage
fprintf('Pixels with coverage < 10%% of max:  random %.1f%%,  strongest %.1f%%,  evenly spaced %.1f%%\n', ...
        100*mean(cov_rand(:) < thr), 100*mean(cov_str(:) < thr), 100*mean(cov_lin(:) < thr));
%% Notes
% It can be seen that the "strongest" selection strategy usually selects rays that are close to diagonally crossing the measurement space since they cross over the most pixels. This produces a cross shaped coverage map which means large parts of the image ends up having no coverage. In contrast, constant intervals produces a noisy but relatively uniform coverage, whilst the baseline random choice produces similarly noisy coverage but notably contain significant blindspots.
