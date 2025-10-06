  function [w,z,SRM,SR,SRE,SRM_seq,r_temp,r_eve_temp,total_power] = SRM_wz(K,N_T,P_max,P_c,noise,bar_g,bar_g_eve,bar_w,bar_z,bar_a,bar_b,bar_beta,bar_h)

num = 1;
maxnum=20;
SRM_temp(num) = 0;
while num<maxnum
        cvx_begin quiet
        cvx_solver mosek
        variable w(2,K) complex 
        variable z(2,1) complex 
        variable alpha_v(K)
        variable beta_v(K)
        variable a(K)
        variable b(K)
        variable c(K)
        variable d(K)
        variable h(K)
        expression total_power
        total_power = z'*z;
        for i = 1:K
            total_power = total_power + w(:,i)'*w(:,i) ;
        end

        expression sum_gw_gz(K)%interference
        for i = 1:K
            sum_gw_gz(i) = (bar_g(i,:)*z)' * (bar_g(i,:)*z); 
            for j = 1:K
                if j ~= i
                 sum_gw_gz(i) = sum_gw_gz(i) + (bar_g(i,:)*w(:,j))' * (bar_g(i,:)*w(:,j));
                end
            end
        end

        expression sum_alpha_beta
        sum_alpha_beta = 0;
        for i = 1:K
            sum_alpha_beta = sum_alpha_beta + (alpha_v(i) - beta_v(i));
        end

        expression sum_gevew(K)
        for i = 1:K
            sum_gevew(i) = 0;
            for j = 1:K
                if j ~= i
                    sum_gevew(i) = sum_gevew(i) +2 * real(bar_w(:,j)'*(bar_g_eve'*bar_g_eve)*w(:,j)) - (bar_g_eve *  bar_w(:,j))'*(bar_g_eve *  bar_w(:,j));
                end
            end
        end

        maximize sum_alpha_beta

        subject to 
            for i = 1:K
    
                alpha_v(i) >= 0;%a
                beta_v(i) >= 0;
                alpha_v(i) - beta_v(i) >= 0;
                
                exp(bar_a(i)) * (1 + a(i) - bar_a(i)) >= 2^alpha_v(i) - 1; %b
                exp(bar_b(i)) * (1 + b(i) - bar_b(i)) >= sum_gw_gz(i) + noise;%c
                
                2 * real((bar_g(i,:) *  bar_w(:,i))' * bar_g(i,:) * (w(:,i) - bar_w(:,i))) + (bar_g(i,:) *  bar_w(:,i))'*(bar_g(i,:) *  bar_w(:,i)) >= exp(a(i) + b(i));%h
                
                2^bar_beta(i) + 2^bar_beta(i) * log(2)* (beta_v(i) - bar_beta(i)) >= exp(c(i)) + 1;    
                sum_gevew(i) + 2 * real((bar_g_eve *  bar_z)' * bar_g_eve * (z - bar_z)) + (bar_g_eve *  bar_z)'*(bar_g_eve *  bar_z) + noise >= exp(d(i));%e
    
                exp(bar_h(i)) * (1 + h(i) -bar_h(i)) >= (bar_g_eve * w(:,i))' * (bar_g_eve * w(:,i));%i
                c(i) + d(i) >= h(i);%j          
           
            end
            total_power <= P_max;

        cvx_end

    for i = 1:K
        inter_eve(i) = ((bar_g_eve*z)'*(bar_g_eve*z));
        for j = 1:K
            if j ~= i
                inter_eve(i) = inter_eve(i) + (bar_g_eve*w(:,j))'*(bar_g_eve*w(:,j));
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
        sum_sec_rate = sum_sec_rate + max(r_temp(i) - r_eve_temp(i),0);
    end
    bar_w = w;
    bar_z = z;

    num = num + 1;
    SRM_temp(num) = sum_sec_rate;
    
    if abs(SRM_temp(num) - SRM_temp(num-1)) < 10^-4
        break;
    end

end

SRM_seq = SRM_temp(2:length(SRM_temp));
SRM = SRM_temp(length(SRM_temp));
SR = 0;
SRE = 0;
for i =1:K
    SR = SR + r_temp(i);
    SRE = SRE + r_eve_temp(i);
end
end