clear;
clc;
clf;

% Plot
Myfont = 14;

Mylinewidth = 2.2;

Mymarkersize = 10;

% subplot(1,2,1)

hold on;

box('on');

set(gca,'LineWidth',1.5);

set(gcf,'color','w');

set(gca,'FontSize',Myfont);


baseName = 'data/out/';
ext = '.mat';



% 1
mid = 'parallel/PSO';
filename = [baseName mid ext];
disp(filename);
load(filename);
A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);
[f_ssr2,x_ssr2] = ecdf(SSR2);
h(1)=plot(x_ssr2, f_ssr2,'-','linewidth',Mylinewidth,'MarkerSize',Mymarkersize,'Color',[0.3059 0.4745 0.6549].*0.9)

% 2
mid = 'parallel/ES-0.4';
filename = [baseName mid ext];
disp(filename);
load(filename);
A = SSR2_set;
disp(['The number of NAN : ',num2str(sum(isnan(A))),newline,'The number of 0   : ',num2str(sum(A == 0))]);
stay = ~isnan(A) & A~=0;
SSR2 = SSR2_set(stay);
disp(['Mean of SSR2:',num2str(mean(SSR2))]);
[f_ssr2,x_ssr2] = ecdf(SSR2);
h(2)=plot(x_ssr2, f_ssr2,'--','linewidth',Mylinewidth,'MarkerSize',Mymarkersize,'Color',[0.3490 0.6314 0.3098].*0.9)

% 3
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
h(3)=plot(x_ssr2, f_ssr2,':','linewidth',Mylinewidth,'MarkerSize',Mymarkersize,'Color',[0.6902    0.4784    0.6314].*0.9)

% 4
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
h(4)=plot(x_ssr2, f_ssr2,'-.','linewidth',Mylinewidth,'MarkerSize',Mymarkersize,'Color',[0.8824 0.3412 0.3490].*0.9)


set(gca, 'GridLineStyle' ,'--')

% xticks(0:1:6)
% xlim([0.1 6])
%ylim([0.3 1.9])
grid on;

legend(h,{'Parallel placement: FeaPSO','Parallel placement: ES-0.4','Orthogonal placement: FeaPSO','Orthogonal placement: ES-0.4'})

ylabel('Cumulative distribution function (CDF)','fontsize',Myfont);

xlabel('Secure sum rate (SSR)  [bit/s/Hz]','fontsize',Myfont);


