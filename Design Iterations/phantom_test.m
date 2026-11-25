clear; clc; close all;
test_phantom=make_phantom(16);
figure; 
imagesc(test_phantom);
axis image;
colormap gray;
axis image;
colormap gray;
title('p = 16 phantom');
test64=make_phantom(64);
figure;
imagesc(test64);
axis image;
colormap gray;
axis image;
colormap gray;
title('p = 64 phantom');

