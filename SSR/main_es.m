clear;clc;

% system setting 
K = 2; %number of users 2,3,4
L = 1; %number of Eves
N_T = 2;% number of waveguides
N=2; % number of pinching antenna in one waveguide

lambda = 3e8/6e9;
eta1 = lambda /4/pi;
lambda_G = 3 * 10^8/ (6 * 10^9)/ 1.4; % lambda/n_neff

P_c = 0.5;
noise = 1;
noise1 = 10^(-10);
xi = 0.1;%QoS requirement

D = 10;
H=3;
mode = 1;%1: parallel，2:orthogonal
gmode = 1; % 1:In-waveguide phase shifts, 2:In-waveguide phase shifts and attenuation
scheme = 4;

P_max = 1;

load('data/in/data_2K_10D_1000N_2rng.mat')



rng(5);

start = 1;
num = 1000;



start_time = datestr(now,'yyyymmdd_HHMMSS');

parfor n = start:num

% loc_x_user

psi_b = squeeze(psi_b_set(n,:,:));

% loc_x_eve
psi_eve = squeeze(psi_eve_set(n,:));



ssr_seq = [];



% [xbest,ff,SR1,SRE1,SSR1]=PSO_x(K,D,N_T,N,H,P_max,mode,gmode,scheme,psi_b,psi_eve,lambda,eta1,lambda_G,noise,noise1);

[xbest,ff,SR1,SRE1,SSR1]=ES_x(K,D,N_T,N,H,P_max,mode,gmode,scheme,psi_b,psi_eve,lambda,eta1,lambda_G,noise,noise1);


ssr_seq = [ssr_seq, ff]

x_pin_1 = xbest(1:N);
x_pin_2 = xbest(N+1:end);
x_pin_1 = x_pin_1';
x_pin_2 = x_pin_2';

try

[f,f_eve] = loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);

bar_g = f;
bar_g_eve = f_eve;

[bar_w,bar_z,bar_a,bar_b,bar_beta,bar_f,bar_g_v,bar_h] = SRM_initialization_new(K,N_T,P_max,P_c,noise,xi,bar_g,bar_g_eve);

[w,z,SRM,SR2,SRE2,SRM_seq,r_temp,r_eve_temp,total_power] = SRM_wz(K,N_T,P_max,P_c,noise,bar_g,bar_g_eve,bar_w,bar_z,bar_a,bar_b,bar_beta,bar_h);

SSR2 = SRM;

ssr_seq = [ssr_seq, SRM_seq]

SSR1_set(n) = SSR1;
SR1_set(n) = SR1;
SRE1_set(n) = SRE1;
SSR2_set(n) = SSR2;
SR2_set(n) = SR2;
SRE2_set(n) = SRE2;

x_pin_1_set(n,:,:) = x_pin_1;
x_pin_2_set(n,:,:) = x_pin_2;
w_set(n,:,:) = w;
z_set(n,:,:) = z;

catch ME
    warning('The %d iteration error: %s：%s', n, ME.message);
    SSR1_set(n) = NaN;
    SR1_set(n)  = NaN;
    SRE1_set(n) = NaN;
    SSR2_set(n) = NaN;
    SR2_set(n)  = NaN;
    SRE2_set(n) = NaN;

    x_pin_1_set(n,:,:) = NaN;
    x_pin_2_set(n,:,:) = NaN;
    w_set(n,:,:)       = NaN;
    z_set(n,:,:)       = NaN;
end

    disp(n);

end

end_time = datestr(now,'yyyymmdd_HHMMSS');
filename = ['data/out/data_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
save(filename, 'K','N_T','N','P_max','mode','scheme','SSR1_set','SR1_set','SRE1_set','SSR2_set','SR2_set','SRE2_set','x_pin_1_set','x_pin_2_set','w_set','z_set','start_time','end_time');


