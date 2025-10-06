function [xbest,ff,SR,SRE,SSR]=PSO_x(K,D,N_T,N,H,P_max,mode,gmode,scheme,psi_b,psi_eve,lambda,eta1,lambda_G,noise,noise1)



E=0.000001;
maxnum=100;% max iteration number
narvs=N_T*N;% number of variables
particlesize=5000;% particle swarm size
c1=1.5;% individual learning factor
c2=1.5;% social learning factor
w2=0.8;% inertia factor
vmax=3;% particle maximum flying speed
v=(2*rand(particlesize,narvs)-1)*1.5;% particle flying speed

if mode==1
    x = (rand(particlesize,narvs)-0.5)+ mean(psi_b(:,1));
elseif mode==2
    x = (rand(particlesize,narvs)-0.5);
    x(:,1:N) = x(:,1:N) + mean(psi_b(:,1));
    x(:,N+1:end) = x(:,N+1:end) + mean(psi_b(:,2));
    
else
    x = rand(particlesize,narvs)*2*D-D;
end


for i=1:particlesize
    x_pin_1 = x(i,1:N);
    x_pin_2 = x(i,N+1:end);
    [g,g_eve]=loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);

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
    [f(i),SR(i),SRE(i)] = finess(K,g,g_eve,w,z,noise);
end
personalbest_x=x;
personalbest_faval=f;
personalbest_SR = SR;
personalbest_SRE = SRE;
[globalbest_faval,i]=min(personalbest_faval);
globalbest_x=personalbest_x(i,:); 
globalbest_SR = personalbest_SR(i);
globalbest_SRE = personalbest_SRE(i);
n=1;
while (n<=maxnum)
	for i=1:particlesize
        x_pin_1 = x(i,1:N);
        x_pin_2 = x(i,N+1:end);
        [g,g_eve]=loc2f(x_pin_1,x_pin_2,mode,gmode,psi_b,psi_eve,D,H,lambda,eta1,lambda_G,noise1);
        
        sum1=zeros(2);
        lambda_k = P_max/K;
        p_k = P_max/K;
        for k = 1:K
            h_k = g(k,:).';
            sum1 = sum1+lambda_k/noise*(h_k*h_k');
            t = (eye(N_T)+sum1)^(-1)*h_k;
            w(k,:) = sqrt(p_k)*t/norm(t);
        end

%         norm(w,'fro')^2
        z = zeros(N_T,1); 
        [f(i),SR(i),SRE(i)] = finess(K,g,g_eve,w,z,noise);
		if f(i)>personalbest_faval(i)
			personalbest_faval(i)=f(i);
			personalbest_x(i,:)=x(i,:);
            personalbest_SR(i) = SR(i);
            personalbest_SRE(i) = SRE(i);
		end
	end
	[globalbest_faval,i]=max(personalbest_faval);
	globalbest_x=personalbest_x(i,:);
    globalbest_SR = personalbest_SR(i);
    globalbest_SRE = personalbest_SRE(i);
	for i=1:particlesize
		v(i,:)=w2*v(i,:)+c1*rand*(personalbest_x(i,:)-x(i,:))...
			+c2*rand*(globalbest_x-x(i,:));
		for j=1:narvs
			if v(i,j)>vmax
				v(i,j)=vmax;
			elseif v(i,j)<-vmax
				v(i,j)=-vmax;
            end
		end
		x(i,:)=x(i,:)+v(i,:);
        
        x(i,1:N) = adjust_x(x(i,1:N), D);
        x(i,N+1:end) = adjust_x(x(i,N+1:end), D);
        
 
    end
    ff(n)=globalbest_faval;
    

n=n+1;
end
xbest=globalbest_x;
SR = globalbest_SR;
SRE = globalbest_SRE;
SSR = ff(end);
