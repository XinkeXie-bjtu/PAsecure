function [f,f_eve] = loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise)
size_psi_b = size(psi_b);
K = size_psi_b(1);
N_1 = length(x_pin_1);
N_2 = length(x_pin_2);


zeta = 0.0092;

y1=D/6;
y2=-D/6;


% pinching antenna coordinates, mode=1 for parallel，2:orthogonal
size_x_1 = size(x_pin_1);
if size_x_1(1)==1
    x_pin_1 = x_pin_1';
end
size_x_2 = size(x_pin_2);
if size_x_2(1)==1
    x_pin_2 = x_pin_2';
end
if mode==1
    psi_1 = [x_pin_1, ones(size(x_pin_1))*y1, ones(size(x_pin_1))*H];
    psi_2 = [x_pin_2, ones(size(x_pin_2))*y2, ones(size(x_pin_2))*H];
    psi_1_0 = [-D, y1, H];
    psi_2_0 = [-D, y2, H];
elseif mode==2
    psi_1 = [x_pin_1, zeros(size(x_pin_1)), ones(size(x_pin_1))*H];
    psi_2 = [zeros(size(x_pin_2)), x_pin_2, ones(size(x_pin_2))*H];
    psi_1_0 = [-D, 0, H];
    psi_2_0 = [0, -D, H];

else
    disp('error: please choose one mode for parallel placement or orthogonal placement');
end

% G
if gmode==1 % In-waveguide phase shifts
for i=1:N_1
    g_1(i)=1/sqrt(N_1)*exp(-1i*2*pi*norm(psi_1_0-psi_1(i,:))/lambda_G);
end
for i=1:N_2
    g_2(i)=1/sqrt(N_2)*exp(-1i*2*pi*norm(psi_2_0-psi_2(i,:))/lambda_G);
end
elseif gmode==2 % In-waveguide phase shifts and attenuation
    for i=1:N_1
        g_1(i)=1/sqrt(N_1)*exp(-(zeta + 1i*2*pi/lambda_G)*norm(psi_1_0-psi_1(i,:)));
    end
    for i=1:N_2
        g_2(i)=1/sqrt(N_2)*exp(-(zeta + 1i*2*pi/lambda_G)*norm(psi_2_0-psi_2(i,:)));
    end
else
    disp('error: please choose one gmode for G');
end
G = [g_1', zeros(size(g_1')); zeros(size(g_2')), g_2']; %2N*2

 
% h K*2N  h_eve 2N
for k = 1:K
    for n = 1:N_1+N_2
        if n<=N_1
            h(k,n)=eta1*exp(-1i*2*pi*norm(psi_b(k,:)-psi_1(n,:))/lambda)/norm(psi_b(k,:)-psi_1(n,:));
        else
            h(k,n)=eta1*exp(-1i*2*pi*norm(psi_b(k,:)-psi_2(n-N_1,:))/lambda)/norm(psi_b(k,:)-psi_2(n-N_1,:));
        end
    end
end



for n = 1:N_1+N_2
    if n<=N_1
        h_eve(n)=eta1*exp(-1i*2*pi*norm(psi_eve-psi_1(n,:))/lambda)/norm(psi_eve-psi_1(n,:));
    else
        h_eve(n)=eta1*exp(-1i*2*pi*norm(psi_eve-psi_2(n-N_1,:))/lambda)/norm(psi_eve-psi_2(n-N_1,:));
    end
end

% f  K*2
f = h*G;
f_eve = h_eve*G;


f = f/sqrt(noise);
f_eve = f_eve/sqrt(noise);

