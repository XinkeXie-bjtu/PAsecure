clear;clc;


baseName = 'data/out/';
ext = '.mat';

mid = 'parallel/PSO';
mid = 'parallel/ES-0.4';
% mid = 'orthogonal/PSO';
mid = 'orthogonal/ES-0.4';

filename = [baseName mid ext];

load(filename);

A = SSR2_set;

disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SR1 = SR1_set(stay);
SR2 = SR2_set(stay);
SRE1 = SRE1_set(stay);
SRE2 = SRE2_set(stay);
SSR1 = SSR1_set(stay);
SSR2 = SSR2_set(stay);

disp(['Mean of SR1:',num2str(mean(SR1))]);
disp(['Mean of SR2:',num2str(mean(SR2))]);
disp(['Mean of SRE1:',num2str(mean(SRE1))]);
disp(['Mean of SRE2:',num2str(mean(SRE2))]);
disp(['Mean of SSR1:',num2str(mean(SSR1))]);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);

x = 0:0.01:40;
% cdf
figure;
hold on
[f_sr1,x_sr1] = ecdf(SR1);
[f_sr2,x_sr2] = ecdf(SR2);
[f_sre1,x_sre1] = ecdf(SRE1);
[f_sre2,x_sre2] = ecdf(SRE2);
[f_ssr1,x_ssr1] = ecdf(SSR1);
[f_ssr2,x_ssr2] = ecdf(SSR2);
plot(x_sr1, f_sr1, 'LineWidth', 2);
plot(x_sr2, f_sr2, 'LineWidth', 2);

plot(x_ssr1, f_ssr1, 'LineWidth', 2);
plot(x_ssr2, f_ssr2, 'LineWidth', 2);

legend('SR1','SR2','SSR1','SSR2');




