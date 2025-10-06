clear;clc;


baseName = 'data/out/';
ext = '.mat';

mid = 'parallel/PSO';
% mid = 'orthogonal/PSO';
mid = 'parallel/ES-0.4';
mid = 'orthogonal/ES-0.4';

filename = [baseName mid ext];

load(filename);

A = SEE2_set;

disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;

SEE2 = SEE2_set(stay);


disp(['Mean of SEE2:',num2str(mean(SEE2))]);

x = 0:0.01:40;
% cdf
figure;
hold on

[f_ssr2,x_ssr2] = ecdf(SEE2);


plot(x_ssr2, f_ssr2, 'LineWidth', 2);

legend('SEE2');



