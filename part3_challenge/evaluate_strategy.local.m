
%% Setup
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_project.m'));
m=150;%repeating the m=150 condition that the program designed for
%gs stands for Gram Schmidt, the algorithm behind our chose_measurements strategy
gs_score=zeros(50,1);
meancos = @(A) (sum(sum((A./vecnorm(A,2,2)) * (A./vecnorm(A,2,2))')) ...
                - size(A,1)) / (size(A,1)^2 - size(A,1));
gs_cos = zeros(size(gs_score));
for seed=100:149
    D = make_scanner(seed);
    M = size(D.A,1);
    gs_S=choose_measurements(D.A,m);
    gs_score(seed-99)=score_design(D,gs_S);
    gs_cos(seed-99)=meancos(full(D.A(gs_S,:)));
end
%% Compare
% Initialize the scores and cosines for the baselines
[scores,cosines,baseline_selections]=run_baselines(100,m);
scores.gs_score=gs_score;
cosines.gs_cos=gs_cos;
plot_score_comparison(scores,m);
cosine_bars(cosines,m);
% Coverage maps: worst, median, and best Gram Schmidt; best of each baseline
[~,worst_GS]=min(gs_score);
[~,best_GS]=max(gs_score);
[~,median_GS]=min(abs(gs_score-median(gs_score)));
[~,best_random]=max(scores.rand_score);
[~,worst_random]=min(scores.rand_score);
[~,best_strongest]=max(scores.str_score);
[~,worst_strongest]=min(scores.str_score);
[~,best_evenly_spaced]=max(scores.lin_score);
[~,worst_evenly_spaced]=min(scores.lin_score);

fprintf('Best Gram Schmidt score: %.2f (seed %d)\n', ...
    gs_score(best_GS),99+best_GS);
fprintf('Mean Gram Schmidt score: %.2f\n', mean(gs_score));
fprintf('Worst Gram Schmidt score: %.2f (seed %d)\n', ...
    gs_score(worst_GS),99+worst_GS);
fprintf('Best Random score: %.2f (seed %d)\n', ...
    scores.rand_score(best_random),99+best_random);
fprintf('Mean Random score: %.2f\n', mean(scores.rand_score));
fprintf('Worst Random score: %.2f (seed %d)\n', ...
    scores.rand_score(worst_random),99+worst_random);
fprintf('Best Strongest score: %.2f (seed %d)\n', ...
    scores.str_score(best_strongest),99+best_strongest);
fprintf('Mean Strongest score: %.2f\n', mean(scores.str_score));
fprintf('Worst Strongest score: %.2f (seed %d)\n', ...
    scores.str_score(worst_strongest),99+worst_strongest);
fprintf('Best Evenly Spaced score: %.2f (seed %d)\n', ...
    scores.lin_score(best_evenly_spaced),99+best_evenly_spaced);
fprintf('Mean Evenly Spaced score: %.2f\n', mean(scores.lin_score));
fprintf('Worst Evenly Spaced score: %.2f (seed %d)\n', ...
    scores.lin_score(worst_evenly_spaced),99+worst_evenly_spaced);

coverage_indices=[worst_GS,median_GS,best_GS,best_random,best_strongest,best_evenly_spaced];
coverage_selections={ ...
    choose_measurements(make_scanner(99+worst_GS).A,m), ...
    choose_measurements(make_scanner(99+median_GS).A,m), ...
    choose_measurements(make_scanner(99+best_GS).A,m), ...
    baseline_selections.rand(:,best_random), ...
    baseline_selections.str(:,best_strongest), ...
    baseline_selections.lin(:,best_evenly_spaced)};
coverage_titles={ ...
    sprintf('Worst Gram Schmidt (seed %d, score %.2f)',99+worst_GS,gs_score(worst_GS)), ...
    sprintf('Median Gram Schmidt (seed %d, score %.2f)',99+median_GS,gs_score(median_GS)), ...
    sprintf('Best Gram Schmidt (seed %d, score %.2f)',99+best_GS,gs_score(best_GS)), ...
    sprintf('Best Random (seed %d, score %.2f)',99+best_random,scores.rand_score(best_random)), ...
    sprintf('Best Strongest (seed %d, score %.2f)',99+best_strongest,scores.str_score(best_strongest)), ...
    sprintf('Best Evenly Spaced (seed %d, score %.2f)',99+best_evenly_spaced,scores.lin_score(best_evenly_spaced))};

coverage_maps=cell(1,6);
for k=1:6
    D=make_scanner(99+coverage_indices(k));
    coverage_maps{k}=reshape(full(D.A(coverage_selections{k},:)')*ones(m,1),D.p,D.p);
end
coverage_max=max(cellfun(@(map) max(map(:)),coverage_maps));
figure;
for k=1:6
    subplot(2,3,k);
    imagesc(coverage_maps{k});
    axis image off;
    clim([0 coverage_max]);
    title(coverage_titles{k});
    colorbar;
end
colormap gray;
%% Runtime Check
runtime_seeds=100:149;
runtime_seconds=zeros(numel(runtime_seeds),4);
for k=1:numel(runtime_seeds)
    D=make_scanner(runtime_seeds(k));
    M=size(D.A,1);

    timer=tic;
    choose_measurements(D.A,m);
    runtime_seconds(k,1)=toc(timer);

    timer=tic;
    randperm(M,m);
    runtime_seconds(k,2)=toc(timer);

    timer=tic;
    maxk(sum(D.A,2),m);
    runtime_seconds(k,3)=toc(timer);

    timer=tic;
    round(linspace(1,M,m));
    runtime_seconds(k,4)=toc(timer);
end
[max_runtime,slowest_index]=max(runtime_seconds(:,1));
fprintf('choose_measurements: max %.3f s (seed %d; limit 5.000 s)\n', ...
    max_runtime,runtime_seeds(slowest_index));
strategy_names={'Random','Strongest','Evenly Spaced'};
for strategy=1:numel(strategy_names)
    [max_runtime,slowest_index]=max(runtime_seconds(:,strategy+1));
    fprintf('%s: max %.6f s (seed %d)\n', ...
        strategy_names{strategy},max_runtime,runtime_seeds(slowest_index));
end
if max(runtime_seconds(:,1))>5
    slow_seeds=runtime_seeds(runtime_seconds(:,1)>5);
    error('choose_measurements exceeded 5 seconds for seed(s) %s (max %.3f s).', ...
        mat2str(slow_seeds),max(runtime_seconds(:,1)));
end
%% Explain in matrix terms
% TODO: what the chosen rows have in common; effect on R_K (use recoverability_map for EXPLANATION only,
%       never inside choose_measurements); overlap structure of chosen rows.
%% Helper functions
function sensitivity(A,S)
    m=size(S,1);
    show = S(round(linspace(1, m, 8)));
    % 1st, ..., 150th strongest
    figure;
    for k = 1:8
        subplot(2,4,k);
        imagesc(reshape(A(show(k),:), p, p));
        % row of A as a p-by-p image
        axis image off; colormap gray; clim([0 1]);
        title(sprintf('row %d', show(k)));
    end
end
function [scores,cosines,selections]= run_baselines(starting_seed,m)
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
    rand_selections=zeros(m,50);
    str_selections=zeros(m,50);
    lin_selections=zeros(m,50);
    for seed=starting_seed:starting_seed+49
        D = make_scanner(seed);
        M = size(D.A,1);
        % Random selection
        rand_S_ind=randperm(M,m);
        % Strongest Rows of A (largest row sums)
        row_strengths=sum(D.A,2);
        [~,str_S_ind]=maxk(row_strengths,m);
        % Evenly spaced rows
        lin_S_ind=round(linspace(1,M,m));
        result_index=seed-starting_seed+1;
        rand_score(result_index)=score_design(D,rand_S_ind);
        str_score(result_index)=score_design(D,str_S_ind);
        lin_score(result_index)=score_design(D,lin_S_ind);
        rand_selections(:,result_index)=rand_S_ind;
        str_selections(:,result_index)=str_S_ind;
        lin_selections(:,result_index)=lin_S_ind;
        % Storing mean cos values
        rand_cos(seed-starting_seed+1) = meancos(full(D.A(rand_S_ind,:)));
        str_cos(seed-starting_seed+1)  = meancos(full(D.A(str_S_ind,:)));
        lin_cos(seed-starting_seed+1)  = meancos(full(D.A(lin_S_ind,:)));
    end
    scores=struct('rand_score',rand_score,'str_score',str_score,'lin_score',lin_score);
    cosines=struct('rand_cos',rand_cos,'str_cos',str_cos,'lin_cos',lin_cos);
    selections=struct('rand',rand_selections,'str',str_selections,'lin',lin_selections);
end
function plot_score_comparison(scores,m)
    figure;
    boxplot([scores.rand_score, scores.str_score, scores.lin_score,scores.gs_score], ...
            'Labels', {'Random', 'Strongest (A*1)', 'Evenly spaced', 'Gram Schmidt'});
    yline(0, '--', 'random baseline');         % J = 0 means no better than random
    ylabel('Score J (% error reduction vs. random)');
    title(sprintf('Baseline and Gram Schmidt strategies over %d scanners, m = %d', ...
        numel(scores.rand_score), m));
    grid on;
end
function cosine_bars(cosines,m)
    cos_means = [mean(cosines.rand_cos), mean(cosines.str_cos), mean(cosines.lin_cos),mean(cosines.gs_cos)];
    figure;
    bar(cos_means);
    xticklabels({'Random', 'Strongest (A*1)', 'Evenly spaced', 'Gram Schmidt'});
    ylabel('Mean cos\theta_{ik} among chosen rows');
    title(sprintf('Overlap of selected measurements over %d scanners, m = %d', ...
                numel(cosines.rand_cos), m));
    grid on;
    fprintf('Mean cos(theta):  random = %.4f,  strongest = %.4f,  evenly spaced = %.4f, Gram Schmidt=%.4f\n', cos_means);
end
