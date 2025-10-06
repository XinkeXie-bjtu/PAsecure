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
mode = 2;%1: parallel，2:orthogonal
gmode = 1; % 1:In-waveguide phase shifts, 2:In-waveguide phase shifts and attenuation
scheme = 4;

P_max = 1;



load('data/in_u/data_2K_10D_1000N_2rng.mat')
load('data/in_p/parallel/ES-0.4.mat')
load('data/in_p/orthogonal/ES-0.4.mat')


rng(5);

start = 1;
num = 1000;


start_time = datestr(now,'yyyymmdd_HHMMSS');

x1_set = x_pin_1_set;
x2_set = x_pin_2_set;

for n = start:num

% loc_x_user

psi_b = squeeze(psi_b_set(n,:,:));

% loc_x_eve
psi_eve = squeeze(psi_eve_set(n,:));

x_pin_1 = x1_set(n,:);
x_pin_2 = squeeze(x2_set(n,:));





[f,f_eve] = loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);

g = f;
g_eve = f_eve;


% w,z
sum1=zeros(2);
lambda_k = P_max/K;
p_k = P_max/K;
for k = 1:K
    h_k = g(k,:).';
    sum1 = sum1+lambda_k/noise*(h_k*h_k');
    t = (eye(N_T)+sum1)^(-1)*h_k;
    w(k,:) = sqrt(p_k)*t/norm(t);
end
z = zeros(N_T,1);

% total_power
total_power = z'*z;
for i = 1:K
    total_power = total_power + w(:,i)'*w(:,i) ;
end
[SSR,SR,SRE] = finess(K,g,g_eve,w,z,noise);

sum_sec_rate = SSR;
SEE1 = sum_sec_rate/(total_power+P_c);


SEE1_set(n) = SEE1;



    disp(n);
    disp(SEE1_set(n));

end

end_time = datestr(now,'yyyymmdd_HHMMSS');
filename = ['data/out/data_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
save(filename, 'K','N_T','N','P_max','mode','scheme','SEE1_set');


