function out = bh(yy1,yy2,opt)
lags = opt.mdl.nlunsp; 
boot = opt.bootstrap.wantBootstrap; 
lenza_primiceri = opt.mdl.lenza_primiceri*(1-boot); 
%% Model description

%%% Structural VAR

% A*y_(t) = B*X_(t-1) + u_(t) , VAR(u_(t)) = diag(D) 

%%% Oil market system

% q_(t) = alpha_(qp)*p_(t) + b_(1)x_(t-1)+ u(*)_(boot1t) 
% y_(t) = alpha_(yp)*p_(t) + b_(2)x_(t-1)+ u(*)_(2t) 
% q_(t) = beta_(qy)*y_(t) + beta_(qp)*p_(t) + deltai(*)_(t) + b_(3)x_(t-1)+ u(*)_(3t) 
% deltai(*)_(t) = psi(*)_(1)*q_(t) + psi(*)_(2)*y_(t)+ psi(*)_(3)*p_(t)...
% + b(*)_(4)x_(t-1)+ u(*)_(4t) 
 
%%% Inventory measurement

% deltai_(t) = xsi*deltai(*)_(t) + e_(t)

%%% Oil market system in terms of observables

% q_(t) = alpha_(qp)*p_(t) + b_(1)x_(t-1)+ u(*)_(1t) 
% y_(t) = alpha_(yp)*p_(t) + b_(2)x_(t-1)+ u(*)_(2t) 
% q_(t) = beta_(qy)*y_(t) + beta_(qp)*p_(t) + xsi ^(-1)*deltai_(t) +
% b_(3)x_(t-1)+ u(*)_(3t) - xsi^(-1)*e_(t)
% deltai_(t) = psi_(1)*q_(t) + psi_(2)*y_(t)+ psi_(3)*p_(t)...
% + b_(4)x_(t-1)+ xsi*u(*)_(4t) + e_(t)


%%% Structural VAR tilde

% A_tilde*y_(t) = B_tilde*X_(t-1) + u_tilde_(t)
% with
% y_(t) = (q_(t), y_(t), p_(t), deltai_(t))
% A_tilde = [1, 0, -alpha_(qp), 0; 
%            0, 1, -alpha_(yp), 0; 
%            1, -beta_(qy), -beta_(qp), -xsi^(-1); 
%            -psi_(1), -psi_(2), -psi_(3), 1] 
% u_tilde_(t) = [u(*)_(1t), u(*)_(2t), u(*)_(3t)- xsi^(-1)*e_(t), xsi*u(*)_(4t) + e_(t)]'
% VAR(u_tilde_(t)) = D_tilde
% D_tilde = [d(*)_(11), 0, 0, 0; 
%            0, d(*)_(22), 0, 0; 
%            0, 0, d(*)_(33)+xsi^(-2)*sigma^(2)_(e), -xsi^(-1)*sigma^(2)_(e); 
%            0, 0, -xsi^(-1)*sigma^(2)_(e), xsi^(2)*d(*)_(44)+sigma^(2)_(e)] 

%%% From (Structural VAR tilde) to (Structural VAR)

% P = [1, 0, 0, 0; 
%            0, 1, 0, 0; 
%            0, 0, 1, 0; 
%            0, 0, rho, 1] 
% rho   = xsi^(-1)*sigma^(2)_(e) / (d(*)_(33)+xsi^(-2)*sigma^(2)_(e))
% u_(t) = P*u_tilde_(t)
% u_(t) = [u(*)_(1t), u(*)_(2t), u(*)_(3t)- xsi^(-1)*e_(t), xsi*u(*)_(4t) + (1-rho/xsi)e_(t)]'
% VAR(u_(t)) = diag(D) 


%% Inputs
% yy1 and yy2 are as follows
% column 1: global crude oil production (in million barrels/day)
% column 2: OECD+6NME industrial production growth
% column 2: real WTI spot oil price (deflated by US CPI)
% column 4: 100*change in proxy for OECD crude oil inventories as a fraction
%           of previous period's oil production
% yy1 = 1958:02 - 1975:01
% yy2 = 1974:02 - 2023:08 
% lags = number of lags

% other choice parameters
nlags=lags;        %number of lags
ndet=1;          %number of deterministic variables (1: constant)
mu=0.5;                  %weight given to first subsample




n=size(yy2,2);          %number of endogenous variables

% Get data matrices for first subsample
[X1,y1,T1]=getXy(yy1,ndet,nlags);
yyy1=y1;
xxx1=X1;
 
% Get data matrices for second subsample
[X2,y2,T2]=getXy(yy2,ndet,nlags);
yyy2=y2; 
xxx2=X2; 

seednumber=140778;
rand('seed',seednumber);
randn('seed',seednumber);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%     ALGORITHM FOR GETTING POSTERIORS OF A, B and D    %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% STEP 1a: Set parameters of the prior distributions for impact coefficients (A) %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



% alpha(qp): short-run price elasticity of oil supply (sign: positive)
% % % % c_alpha_qp = 0.1;
% % % % sigma_alpha_qp = 10;% 0.2;
% % % % nu_alpha_qp = .03; %3;
c_alpha_qp = 0.1;
sigma_alpha_qp = 0.2;
nu_alpha_qp = 3;
% sigma_alpha_qp =  0.2;
% nu_alpha_qp = 3;

% prior_alpha_qp=student_pos_prior(y1,c_alpha_qp,sigma_alpha_qp,nu_alpha_qp);
%plot(y1,prior_alpha_qp,'b','linewidth',3)

% alpha(yp): short-run oil price elasticity of global demand (sign: negative)


c_alpha_yp = -0.05;
sigma_alpha_yp = 0.1;
nu_alpha_yp = 3;

% % c_alpha_yp = -0.05;
% % sigma_alpha_yp = 2;%0.1;
% % nu_alpha_yp = .1; %3;
% sigma_alpha_yp = 0.1;
% nu_alpha_yp = 3;
% prior_alpha_yp = student_neg_prior(x1,c_alpha_yp,sigma_alpha_yp,nu_alpha_yp);
%plot(x1,prior_alpha_yp,'b','linewidth',3)

% beta(qy): income elasticity of oil demand (sign: positive)

c_beta_qy = 0.7;
sigma_beta_qy = 0.2;
nu_beta_qy = 3;


% % c_beta_qy = 0.7;
% % sigma_beta_qy = 10;%0.2;
% % nu_beta_qy = .075;%3;
% sigma_beta_qy = 0.2;
% nu_beta_qy = 3;
% prior_beta_qy = student_pos_prior(y1,c_beta_qy,sigma_beta_qy,nu_beta_qy);
%plot(y1,prior_beta_qy,'b','linewidth',3)

% beta(qp): short-run price elasticity of oil demand (sign: negative)
c_beta_qp = -0.1;
sigma_beta_qp = 0.2;
nu_beta_qp = 3;

% % c_beta_qp = -0.1;
% % sigma_beta_qp = 3.5;%0.2;
% % nu_beta_qp = .1;%3;
% sigma_beta_qp = 0.2;
% nu_beta_qp = 3;
% prior_beta_qp = student_neg_prior(x1,c_beta_qp,sigma_beta_qp,nu_beta_qp);
%plot(x1,prior_beta_qp,'b','linewidth',3)

% chi: OECD fraction of true oil inventories (about 60-65%)
alpha_k = 15;
beta_k = 10;
% prior_k = beta_prior(f1,alpha_k,beta_k);
%plot(f1,prior_k,'b','linewidth',3)

% psi1: short-run production elasticity of inventory demand (sign:
%       unrestricted)
c_psi1 = 0;
sigma_psi1 = 0.5;
nu_psi1 = 3;
% prior_psi1 = student_prior(z1,c_psi1,sigma_psi1,nu_psi1);
%plot(z1,prior_psi1,'b','linewidth',3)

% psi3: short-run price elasticity of inventory demand (sign: unrestricted)
c_psi3 = 0;
sigma_psi3 = 0.5;
nu_psi3 = 3;
% prior_psi3 = student_prior(z1,c_psi3,sigma_psi3,nu_psi3);
%plot(z1,prior_psi3,'b','linewidth',3)

% rho: importance of measurement error (between 0 and chi)
% prior conditional on chi
chi = alpha_k/(alpha_k+beta_k);
mean_rho = 0.25*chi;
std_rho = 0.12*chi;
[alpha_l,beta_l] = GetBetaParameters(mean_rho,std_rho);
% prior_lambda = beta_prior(f1,alpha_l,beta_l);
%plot(f1,prior_lambda,'b','linewidth',3)

%Prior for det(Atilde)
zeta_h1 = 1;       % overall weight put on the prior for h1
mu_h1 = 0.6;       % location parameter of the prior (obtained by simulation: see simulate_h1.m)
sig_h1 = 1.6;      % scale parameter of the prior (obtained by simulation: see simulate_h1.m)
nu_h1 = 3;         % degrees of freedom
lam_h1 = 2;        % determines asymmetry of the prior
% prior_h1 = log(1/sig_h1) + log(tpdf((z1-mu_h1)/sig_h1,nu_h1)) + log(normcdf(lam_h1*z1/sig_h1));
%plot(z1,exp(prior_h1),'b','linewidth',3)

%Prior for H(2,2)
mu_h2 = 0.8;       % loction parameter of the prior
sig_h2 = 0.2;      % scale parameter of the prior
nu_h2 = 3;         % degrees of freedom
% prior_h22 = student_prior(z1,mu_h2,sig_h2,nu_h2);
%plot(z1,prior_h22,'b','linewidth',3)


% Set arbitrary initial values for elements of A (prior mode/mean of
% elements in A and L)
A_old=[c_alpha_qp; c_alpha_yp; c_beta_qy; c_beta_qp; alpha_k/(alpha_k+beta_k); ...
    c_psi1; c_psi3; alpha_k/(alpha_k+beta_k)*alpha_l/(alpha_l+beta_l)];
% A_old(1,1)= log(A_old(1,1));
% A_old(2,1)= log(-A_old(2,1));
% A_old(3,1)= log(A_old(3,1));
% A_old(4,1)= log(-A_old(4,1));
c=size(A_old,1);           %number of parameters in A to be estimated
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% STEP 1b: Set informative priors on lagged coefficients (B) %
%          and for inverse of diagonal elements (D)          %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute standard deviation of each series residual via an OLS regression
% to be used in setting the prior (here: AR(12))
[s11,uhat1]=sd_prior(yy1(:,1),nlags);
[s22,uhat2]=sd_prior(yy1(:,2),nlags);
[s33,uhat3]=sd_prior(yy1(:,3),nlags);
[s44,uhat4]=sd_prior(yy1(:,4),nlags);

% See Doan (2013) for choices of values of hyperparameters (Minnesota-type prior)
lambda0=0.5;     %overall confidence in prior
lambda1=1;       %confidence on higher-order lags (lambda1 = 0 gives all lags equal weight)
lambda2=1;       %confidence in other-than-own lags
lambda3=100;     %tightness of constant term

% The mean for D is calibrated on diagonal elements in omega
uhat=[uhat1 uhat2 uhat3 uhat4];
S=uhat'*uhat/T1;

kappa=2;                          %prior
kappastar=kappa+(mu*T1+T2)/2;     %posterior kappa

% Specify the prior mean of the coefficients of the 4 equations of the VAR
% and their prior covariance
% PRIOR MEAN
m=zeros(n,(n*nlags+1));
m(1,3)=0.1;
m(3,3)=-0.1;

% PRIOR COVARIANCE
v1 = 1:nlags;
v1 = v1'.^(-2*lambda1);
v2 = 1./diag(S);
v3 = kron(v1,v2);
v3 = lambda0^2*[v3; lambda3^2];
v3 = 1./v3;
Pinv = diag(sqrt(v3)); 

% Compute summary statistics of the observed data for first subsample:
Syy1=yyy1'*yyy1;
Sxx1=xxx1'*xxx1;
Sxy1=yyy1'*xxx1;
zeta1=(Syy1-Sxy1*inv(Sxx1)*Sxy1');

% Compute summary statistics of the observed data for second subsample:
Syy2=yyy2'*yyy2;
Sxx2=xxx2'*xxx2;
Sxy2=yyy2'*xxx2;
zeta2=(Syy2-Sxy2*inv(Sxx2)*Sxy2');

omega_tildeT=(mu*T1+T2)\(mu*zeta1+zeta2);

Xtilde=[sqrt(mu).*xxx1;xxx2;Pinv]; 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Get starting values for A via optimization %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%fixed parameter values
param=[c_alpha_qp;sigma_alpha_qp;nu_alpha_qp;c_alpha_yp;sigma_alpha_yp;nu_alpha_yp; ...
    c_beta_qy;sigma_beta_qy;nu_beta_qy;c_beta_qp;sigma_beta_qp;nu_beta_qp; ...
    alpha_k;beta_k;c_psi1;sigma_psi1;nu_psi1;c_psi3;sigma_psi3;nu_psi3; ...
    vec(omega_tildeT);kappastar;kappa;T1;T2;mu_h1;sig_h1;nu_h1;lam_h1;zeta_h1; ...
    mu_h2;sig_h2;nu_h2]; 
 
% f_anon = @(theta_hat) post_val_m(theta_hat,param,S,m,yyy1,yyy2,Pinv,Xtilde,mu);
f_anon = @(theta_hat) post_val_m(theta_hat,param,S,m,yyy1,yyy2,Pinv,xxx1,xxx2,mu,lenza_primiceri);

% load posterior_opt
% %starting value for theta
% A_old = A_m_opt;
theta_zero=A_old;   %mode/mean of prior distributions
if boot
    display ="none"; 
else
     display ="iter"; 
end
if lenza_primiceri
    % [theta_max,val_max] = simulannealbnd(f_anon,theta_max,[],[],options);
    options = optimset('LargeScale','off','MaxFunEvals',50000,'Display',display);
    % Here are the parameters of the Primiceri Lenza's approach on how to
    % estimate VAR after 2020
    s_0 = 20;
    s_1 = 60; 
    s_2 = 20;
    rho = .8;
    theta_zero = [theta_zero;s_0;s_1;s_2;rho];
    lb = ones(size(theta_zero,1),1)*(-999);
    lb(1) = 0;
    lb(3) = 0;
    lb(9) = 0;
    lb(10) = 0;
    lb(11) = 0;
    lb(12) = 0;
    ub = ones(size(theta_zero,1),1)*999;
    ub(2) = 0;
    ub(4) = 0;
    ub(12) = 1;
    [theta_max,~,~,~,~,~] = fmincon(f_anon,theta_zero,[],[],[],[],lb,ub,[],options);

else
    options = optimset('LargeScale','off','MaxFunEvals',2000,'Display','final');

    lb = ones(size(theta_zero,1),1)*(-999);
    lb(1) = 0;
    lb(3) = 0;
    ub = ones(size(theta_zero,1),1)*999;
    ub(2) = 0;
    ub(4) = 0; 
    [theta_max,~,~,~,~,~] = fmincon(f_anon,theta_zero,[],[],[],[],lb,ub,[],options);

end

% options = optimset('LargeScale','off','MaxFunEvals',1000,'Display','none');
% % [theta_max,val_max] =  patternsearch(f_anon,theta_zero,[],[],[],[],[],[],[],options);
% % 
% % [theta_max,val_max] = simulannealbnd(f_anon,theta_max,[],[],options);
% % options = optimset('LargeScale','off','MaxFunEvals',50000,'Display','iter');
% [theta_max,~,~,~,~,~] = fminunc(f_anon,theta_zero,options);
% theta_max(8,1) = 0; 
% theta_max(1,1) = exp(theta_max(1,1)); 
% theta_max(2,1) = -exp(theta_max(2,1));
% theta_max(3,1) = exp(theta_max(3,1));
% theta_max(4,1) = -exp(theta_max(4,1));
[B, u, yyy2, xxx2]  = post_val_prms(theta_max,param,S,m,yyy1,yyy2,Pinv,xxx1,xxx2,mu,boot); 

A_tilde=[1 0 -theta_max(1,1) 0;  
    0 1 -theta_max(2,1) 0; ...
    1 -theta_max(3:4,1)' -1/theta_max(5,1);
    -theta_max(6,1) 0 -theta_max(7,1) 1]; % this is the matrix in (35) of BH paper. 

%u = u(1:size(xxx1,1)+size(xxx2,1),:);  
P=eye(size(A_tilde,1));
P(4,3)=theta_max(8,1); 
A = P*A_tilde;  
u2=(A*yyy2'-B*xxx2')';
u1=(A*yyy1'-B*xxx1')'; % this error is not scaled by the importance give to the first part of the sample 
d = var(u2); 
B_tilde=inv(P)*B; 
u_tilde1 = A_tilde*yyy1'-B_tilde*xxx1'; % these are needed to get the shocks cleaned of the inventory measurement error
u_tilde2 = A_tilde*yyy2'-B_tilde*xxx2'; % these are needed to get the shocks cleaned of the inventory measurement error

%divide shocks into structural shocks and measurement error
chi=theta_max(5,1);
rho=theta_max(8,1);
d33=d(3);
d44=d(4); 


V               = [d33 -rho*d33; -rho*d33 (d44+rho^2*d33)]; % This is equation F4 of the online appendix
Z               = [d33*(1-rho/chi) 0; 0 (d44+rho*(rho-chi)*d33)/chi; -rho*d33 rho*chi*d33]; % This is equation F12 of the online appendix
HH              = Z*inv(V);% This is equation F13 of the online appendix
% output of the function:  
% if boot 
    % out.chi         = chi;
    % out.A_tilde     = A_tilde;
    % out.A_tilde     = A
% else
    out.uhat1       = (HH*u_tilde1(3:4,:))'; % these are the shocks of equation F13
    out.uhat2       = (HH*u_tilde2(3:4,:))'; % these are the shocks of equation F13
    out.chi         = chi;
    out.B           = B; % This is the B of eq (1) of the paper.
    out.A_tilde     = A_tilde;
    out.A           = A;
    out.u           = u;  % This is the u of eq (1) of the paper.
    out.B_tilde     = B_tilde;
    out.u_tilde     = (inv(P)*u')';
    out.u_tilde1    = u_tilde1';
    out.u_tilde2    = u_tilde2';
    out.u2=u2;
    out.u1=u1; % this error is not scaled by the importance give to the first part of the sample
    out.yyy2=yyy2;
    out.xxx2=xxx2;
    out.xxx1=xxx1; 
% end
% Eq (1): A*Y = B*X + u
% Eq (2): Y = inv(A)*B*X + inv(A)*u
% Eq (2): Y = BVAR*X + uVAR


