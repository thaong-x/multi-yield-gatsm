function  [B,  u, yyy2, xxx2]=post_val_prms(theta_hat,param,S,m,yyy1,yyy2,Pinv,xxx1,xxx2,mu,boot)

A_tilde=[1 0 -theta_hat(1,1) 0; ...
    0 1 -theta_hat(2,1) 0; ...
         1 -theta_hat(3:4,1)' -1/theta_hat(5,1);... 
         -theta_hat(6,1) 0 -theta_hat(7,1) 1];  % this is the matrix in (35) of BH paper.

P=eye(size(S,1));
P(4,3)=theta_hat(8,1); 
A=P*A_tilde; % this is the matrix in the appendix of paper, between eq. F2 and eq. F3

% now construct the dummy variable of Lenza Primiceri
[T_yyy2, N_yyy2] = size(yyy2);
[T_xxx2, N_xxx2] = size(xxx2);
d_yyy2 = ones(T_yyy2, N_yyy2); 
d_xxx2 = ones(T_xxx2, N_xxx2); 
dummy  = ones(T_yyy2, 1);
if boot == 0
    dummy(543)  = theta_hat(9);
    dummy(544)  = theta_hat(10);
    dummy(545)  = theta_hat(11);
    d_max = T_yyy2-545;
    dummy(546:end)  = 1+(theta_hat(11)-1)*theta_hat(12).^(1:d_max);
end
d_yyy2(543:end,:) = repmat(dummy(543:end),1,N_yyy2); 
d_xxx2(543:end,:) = repmat(dummy(543:end),1,N_xxx2); 
Xtilde=[sqrt(mu).*xxx1;xxx2./d_xxx2;Pinv];
Ytilde1=[sqrt(mu).*(yyy1*A(1,:)');(yyy2./d_yyy2)*A(1,:)';Pinv'*m(1,:)'];
Ytilde2=[sqrt(mu).*(yyy1*A(2,:)');(yyy2./d_yyy2)*A(2,:)';Pinv'*m(2,:)'];
Ytilde3=[sqrt(mu).*(yyy1*A(3,:)');(yyy2./d_yyy2)*A(3,:)';Pinv'*m(3,:)'];
Ytilde4=[sqrt(mu).*(yyy1*A(4,:)');(yyy2./d_yyy2)*A(4,:)';Pinv'*m(4,:)'];

m_star1=(Xtilde'*Xtilde)\(Xtilde'*Ytilde1);
m_star2=(Xtilde'*Xtilde)\(Xtilde'*Ytilde2);
m_star3=(Xtilde'*Xtilde)\(Xtilde'*Ytilde3);
m_star4=(Xtilde'*Xtilde)\(Xtilde'*Ytilde4); 
u1 =  Ytilde1 - Xtilde*m_star1; 
u2 =  Ytilde2 - Xtilde*m_star2; 
u3 =  Ytilde3 - Xtilde*m_star3; 
u4 =  Ytilde4 - Xtilde*m_star4; 

u = [u1 u2 u3 u4];
B  = [m_star1'
m_star2'
m_star3'
m_star4'];
yyy2 = yyy2./d_yyy2;
xxx2 = xxx2./d_xxx2;
