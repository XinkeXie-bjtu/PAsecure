function [xbest,ff,SR,SRE,SSR]=ES_x(K,D,N_T,N,H,P_max,mode,gmode,scheme,psi_b,psi_eve,lambda,eta1,lambda_G,noise,noise1)



Delta = 3e8/6e9/2;

d=0.4; % search step size
xbest = zeros(1,4);
bestf = 0;
bestsr = 0;
bestsre = 0;
k=1;


for x11=-D:d:D
    for x12 = x11+Delta:d:D
        for x21 = -D:d:D
            for x22 = x21+Delta:d:D
                x_pin_1 = [x11,x12];
                x_pin_2 = [x21,x22];
                [g,g_eve]=loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);
                if scheme ==1
                    V = g;
                    norm_v = vecnorm(V,2,2);
                    avg_p = sqrt(P_max*norm_v.^2/sum(norm_v.^2));
                    w = V./norm_v.*avg_p;
                elseif scheme ==2
                    V = (g'*(g*g')^(-1)).';
                    norm_v = vecnorm(V,2,2);
                    avg_p = sqrt(P_max*norm_v.^2/sum(norm_v.^2));
                    w = V./norm_v.*avg_p;
                elseif scheme ==3
                    V = (g'*(g*g'+noise*eye(N_T))^(-1)).';  
                    norm_v = vecnorm(V,2,2);
                    avg_p = sqrt(P_max*norm_v.^2/sum(norm_v.^2));
                    w = V./norm_v.*avg_p;
                elseif scheme ==4
                    sum1=zeros(2);
                    lambda_k = P_max/K;
                    p_k = P_max/K;
                    for k = 1:K
                        h_k = g(k,:).';
                        sum1 = sum1+lambda_k/noise*(h_k*h_k');
                        t = (eye(N_T)+sum1)^(-1)*h_k;
                        w(k,:) = sqrt(p_k)*t/norm(t);
                    end
                end
                z = zeros(N_T,1); %1是L 窃听者数量
                [f,SR,SRE] = finess(K,g,g_eve,w,z,noise);
                if f>bestf
                    xbest = [x_pin_1,x_pin_2];
                    bestf = f;
                    bestsr = SR;
                    bestsre = SRE;
                    ff(k) = bestf;
                    k = k+1;
                end
            end
        end
    end
end

SR = bestsr;
SRE = bestsre;
SSR = ff(end);

