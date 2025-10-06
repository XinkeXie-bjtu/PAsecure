clear;clc;

% system setting 
K = 2; %number of users 2,3,4
L = 1; %number of Eves（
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

load('data/in_u/data_2K_10D_1000N_2rng.mat')
load('data/in_p/parallel/ES-0.4.mat')



rng(5);

start = 1;
num = 1000;



start_time = datestr(now,'yyyymmdd_HHMMSS');

x1_set = x_pin_1_set;
x2_set = x_pin_2_set;

parfor n = start:num

% loc_x_user

psi_b = squeeze(psi_b_set(n,:,:));

% loc_x_eve
psi_eve = squeeze(psi_eve_set(n,:));

x_pin_1 = x1_set(n,:);
x_pin_2 = squeeze(x2_set(n,:));



try

[f,f_eve] = loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);

bar_g = f;
bar_g_eve = f_eve;

[bar_w,bar_z,bar_a,bar_b,bar_beta,bar_f,bar_g_v,bar_h] = SCA_initialization_new(K,N_T,P_max,P_c,noise,xi,bar_g,bar_g_eve);

[w,z,SEE,SEE_seq,rate_user,rate_eve,total_power] = SCA_wz(K,N_T,P_max,P_c,noise,bar_g,bar_g_eve,bar_w,bar_z,bar_a,bar_b,bar_beta,bar_f,bar_g_v,bar_h);
SEE2 = SEE;




SEE2_set(n) = SEE2;

x_pin_1_set(n,:,:) = x_pin_1;
x_pin_2_set(n,:,:) = x_pin_2;
w_set(n,:,:) = w;
z_set(n,:,:) = z;

catch ME
    warning('The %d iteration error: %s', n, ME.message);
    SEE2_set(n) = NaN;


    x_pin_1_set(n,:,:) = NaN;
    x_pin_2_set(n,:,:) = NaN;
    w_set(n,:,:)       = NaN;
    z_set(n,:,:)       = NaN;
end

    disp(n);
    disp(SEE2_set(n));

end

end_time = datestr(now,'yyyymmdd_HHMMSS');
filename = ['data/out/data_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
save(filename, 'K','N_T','N','P_max','mode','scheme','SEE2_set','x_pin_1_set','x_pin_2_set','w_set','z_set','start_time','end_time');


