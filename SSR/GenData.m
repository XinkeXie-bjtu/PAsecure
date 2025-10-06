K = 2; %number of users 2,3,4

D = 10;

rng(2);

num = 1000;

for n = 1:num

    % loc_x_user
    for i = 1:K
        psi_b(i,:) = [rand(1)*D*2 - D, rand(1)*D*2 - D, 0];
    end
    % loc_x_eve
    psi_eve = [rand(1)*D*2 - D, rand(1)*D*2 - D, 0];
    
    psi_b_set(n,:,:)=psi_b;
    psi_eve_set(n,:)=psi_eve;
end
save('data/in/data_2K_10D_1000N_2rng.mat','psi_b_set','psi_eve_set');