function [sum_sec_rate,sum_rate,sum_rate_eve] = finess(K,bar_g,bar_g_eve,w,z,noise)


        for i = 1:K
            sum_gw_gz(i) = (bar_g(i,:)*z)' * (bar_g(i,:)*z); 
            for j = 1:K
                if j ~= i
                 sum_gw_gz(i) = sum_gw_gz(i) + (bar_g(i,:)*w(:,j))' * (bar_g(i,:)*w(:,j));
                end
            end
        end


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
    sum_rate = 0;
    sum_rate_eve = 0;
    for i = 1:K
        sum_sec_rate = sum_sec_rate + max(r_temp(i) - r_eve_temp(i),0);
        sum_rate = sum_rate + r_temp(i);
        sum_rate_eve = sum_rate_eve + r_eve_temp(i);
    end
