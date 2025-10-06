function [bar_w,bar_z,bar_a,bar_b,bar_beta,bar_f,bar_g_v,bar_h] = SCA_initialization_new(K,N_T,P_max,P_c,noise,xi,bar_g,bar_g_eve)


b = [zeros(1,K+1) noise]';

for i = 1:K
    Omega_v(:,:,i) = zeros(K+2,(K+1)*N_T);
    for j = 1:K+1
        Omega_v(j,(j-1)*N_T+1:j*N_T,i) = bar_g(i,:);
    end
end

cvx_begin quiet
cvx_solver sdpt3
variable w(N_T,K) complex 
variable z(N_T,1) complex 
expression total_power_temp

total_power_temp = z'*z;

for i = 1:K
    total_power_temp = total_power_temp + w(:,i)'* w(:,i);
end

expression f
f = [];

for i = 1:K
    f = [f w(:,i)'];     
end
f = [f z']';

%minimize total_power_temp
subject to 

    for i = 1:K
        imag(bar_g(i,:) * w(:,i)) == 0;
        real(sqrt(1 + 1/(2^xi - 1)) * (bar_g(i,:) * w(:,i))) >= norm( Omega_v(:,:,i) * f + b );       
    end
    
  total_power_temp <= P_max;
       
cvx_end

for i = 1:K
    sum_gw_gz(i) = ((bar_g(i,:)*z)'*(bar_g(i,:)*z));
    for j = 1:K
        if j ~= i
            sum_gw_gz(i) = sum_gw_gz(i) + ((bar_g(i,:)*w(:,j))'*(bar_g(i,:)*w(:,j)));
        end
     end
end


for i = 1:K
        inter_eve(i) = ((bar_g_eve*z)'*(bar_g_eve*z));
        for j = 1:K
            if j ~= i
                inter_eve(i) = inter_eve(i) + ((bar_g_eve*w(:,j))'*(bar_g_eve*w(:,j)));
            end
        end
 end
    
    for i = 1:K
        r_temp(i) = real(log2(1 + ((bar_g(i,:)*w(:,i))'*(bar_g(i,:)*w(:,i)))/(sum_gw_gz(i) + noise)));
        r_eve_temp(i) = real(log2(1 + ((bar_g_eve*w(:,i))'*(bar_g_eve*w(:,i)))/(inter_eve(i) + noise)));
    end
    sum_sec_rate = 0;
    for i = 1:K
        bar_a(i) = log(2^r_temp(i) - 1);
        bar_b(i) = real(log(sum_gw_gz(i) + noise));
        bar_h(i) = real(log((bar_g_eve*w(:,i))'*(bar_g_eve*w(:,i))));
        bar_beta(i) = r_eve_temp(i);
        sum_sec_rate = sum_sec_rate + max(0,r_temp(i) - r_eve_temp(i));
    end
    bar_w = w;
    bar_z = z;
    bar_f = real(log(sum_sec_rate/(total_power_temp + P_c)));
    bar_g_v = real(log(total_power_temp + P_c));
end