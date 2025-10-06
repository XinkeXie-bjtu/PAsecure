clear;clc;


baseName = 'data/out/';
ext = '.mat';

% cdf

hold on

mid = 'parallel/PSO';
% mid = 'orthogonal/MRT_PSO';
filename = [baseName mid ext];
disp(filename);
load(filename);

A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);
[f_ssr2,x_ssr2] = ecdf(SSR2);
plot(x_ssr2, f_ssr2, 'LineWidth', 2);


mid = 'parallel/ES-0.4';
% mid = 'orthogonal/MRT_PSO';
filename = [baseName mid ext];
disp(filename);
load(filename);

A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);

[f_ssr2,x_ssr2] = ecdf(SSR2);
plot(x_ssr2, f_ssr2, 'LineWidth', 2);



mid = 'orthogonal/PSO';
filename = [baseName mid ext];
disp(filename);
load(filename);

A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);

[f_ssr2,x_ssr2] = ecdf(SSR2);
plot(x_ssr2, f_ssr2, 'LineWidth', 2);



mid = 'orthogonal/ES-0.4';
filename = [baseName mid ext];
disp(filename);
load(filename);

A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);

[f_ssr2,x_ssr2] = ecdf(SSR2);
plot(x_ssr2, f_ssr2, 'LineWidth', 2);



legend('parallel:pso','parallel:es0.4','orthogonal:pso','orthogonal:es0.4');




