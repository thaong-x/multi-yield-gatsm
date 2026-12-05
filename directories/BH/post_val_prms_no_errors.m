function  [B,  err]=post_val_prms_no_errors(theta_hat,param,S,m,yyy1,yyy2,Pinv,Xtilde,mu)

c_alpha_qp=param(1);
sigma_alpha_qp=param(2);
nu_alpha_qp=param(3);
c_alpha_yp=param(4);
sigma_alpha_yp=param(5);
nu_alpha_yp=param(6);
c_beta_qy=param(7); 
sigma_beta_qy=param(8);
nu_beta_qy=param(9);
c_beta_qp=param(10);
sigma_beta_qp=param(11);
nu_beta_qp=param(12);
alpha_k=param(13);
beta_k=param(14);
c_psi1=param(15);
sigma_psi1=param(16);
nu_psi1=param(17);
c_psi3=param(18);
sigma_psi3=param(19);
nu_psi3=param(20);
omega_tildeT=reshape(param(21:36),4,4);
kappastar=param(37);
kappa=param(38);
T1=param(39);
T2=param(40);
mu_h1=param(41);
sig_h1=param(42);
nu_h1=param(43);
lam_h1=param(44);
zeta_h1=param(45);
mu_h2=param(46);
sig_h2=param(47); 
nu_h2=param(48);


% 
A_tilde=[1 0 -theta_hat(1,1) 0; 0 1 -theta_hat(2,1) 0; ...
         1 -theta_hat(3:4,1)' -1; 
         -theta_hat(5,1) 0 -theta_hat(6,1) 1];  % this is the matrix in (35) of BH paper.

     
P=eye(size(S,1));
A=P*A_tilde;

Ytilde1=[sqrt(mu).*(yyy1*A(1,:)');yyy2*A(1,:)';Pinv'*m(1,:)'];
Ytilde2=[sqrt(mu).*(yyy1*A(2,:)');yyy2*A(2,:)';Pinv'*m(2,:)'];
Ytilde3=[sqrt(mu).*(yyy1*A(3,:)');yyy2*A(3,:)';Pinv'*m(3,:)'];
Ytilde4=[sqrt(mu).*(yyy1*A(4,:)');yyy2*A(4,:)';Pinv'*m(4,:)'];

m_star1=(Xtilde'*Xtilde)\(Xtilde'*Ytilde1);
m_star2=(Xtilde'*Xtilde)\(Xtilde'*Ytilde2);
m_star3=(Xtilde'*Xtilde)\(Xtilde'*Ytilde3);
m_star4=(Xtilde'*Xtilde)\(Xtilde'*Ytilde4);
err1 =  Ytilde1 - Xtilde*m_star1; 
err2 =  Ytilde2 - Xtilde*m_star2; 
err3 =  Ytilde3 - Xtilde*m_star3; 
err4 =  Ytilde4 - Xtilde*m_star4; 

err = [err1 err2 err3 err4];
B  = [m_star1'
m_star2'
m_star3'
m_star4'];

