function out = bhBoot(yy1,yy2,lags,thetaOpt)

%%% Code to replicate the 4-variable oil market VAR(12) model proposed in:
%%% Baumeister and Hamilton, "Structural Interpretation of Vector Autoregressions
%%% with Incomplete Identification: Revisiting the Role of Oil Supply and
%%% Demand Shocks", American Economic Review;
%%% see Figures 7-9 and Tables 2-4

%%% By Christiane Baumeister and James D. Hamilton
%%% (July 2015; updated Oct 2015; updated Nov 2017)

%%% BENCHMARK CASE

% NOTE:      
% The parameter xsi is the tuning parameter for the MH step and has to be
% re-set for each application such that it implies a 30-35% acceptance ratio.
% If acceptance ratio is too high, make xsi bigger;
% if acceptance ratio is too low, make xsi smaller.

% other choice parameters
nlags=lags;        %number of lags
ndet=1;          %number of deterministic variables (1: constant)
mu=0;                  %weight given to first subsample

% column 1: global crude oil production (in million barrels/day)
% column 2: real WTI spot oil price (deflated by US CPI)
% column 3: OECD+6NME industrial production
% column 4: 100*change in proxy for OECD crude oil inventories as a fraction
%           of previous period's oil production
% column 5: real refiners' acquisition cost of crude oil imports (starts in
%           1974M1, before that '1' indicates missing data)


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
c_alpha_qp = 0.1;
sigma_alpha_qp = 0.2;
nu_alpha_qp = 3;
% prior_alpha_qp=student_pos_prior(y1,c_alpha_qp,sigma_alpha_qp,nu_alpha_qp);
%plot(y1,prior_alpha_qp,'b','linewidth',3)

% alpha(yp): short-run oil price elasticity of global demand (sign: negative)
c_alpha_yp = -0.05;
sigma_alpha_yp = 0.1;
nu_alpha_yp = 3;
% prior_alpha_yp = student_neg_prior(x1,c_alpha_yp,sigma_alpha_yp,nu_alpha_yp);
%plot(x1,prior_alpha_yp,'b','linewidth',3)

% beta(qy): income elasticity of oil demand (sign: positive)
c_beta_qy = 0.7;
sigma_beta_qy = 0.2;
nu_beta_qy = 3;
% prior_beta_qy = student_pos_prior(y1,c_beta_qy,sigma_beta_qy,nu_beta_qy);
%plot(y1,prior_beta_qy,'b','linewidth',3)

% beta(qp): short-run price elasticity of oil demand (sign: negative)
c_beta_qp = -0.1;
sigma_beta_qp = 0.2;
nu_beta_qp = 3;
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
zeta1=0;%(Syy1-Sxy1*inv(Sxx1)*Sxy1');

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

f_anon = @(theta_hat) post_val_m(theta_hat,param,S,m,yyy1,yyy2,Pinv,Xtilde,mu);
% load posterior_opt
% %starting value for theta
% A_old = A_m_opt;
theta_zero=thetaOpt;   %mode/mean of prior distributions
 
options = optimset('LargeScale','off','MaxFunEvals',1000,'Display','off');
% [theta_max,val_max] =  patternsearch(f_anon,theta_zero,[],[],[],[],[],[],[],options);
% 
% [theta_max,val_max] = simulannealbnd(f_anon,theta_max,[],[],options);
% options = optimset('LargeScale','off','MaxFunEvals',50000,'Display','iter');
[theta_max,~,~,~,~,~] = fminunc(f_anon,theta_zero,options);
%find Hessian of log posterior
% start MH algorithm with theta_max
A_old=theta_max;   

[B, err]  = post_val_prms(theta_max,param,S,m,yyy1,yyy2,Pinv,Xtilde,mu); 
 
out.B  = B; 
out.err = err(1:size(xxx1,1)+size(xxx2,1),:);


out.A_tilde=[1 0 -A_old(1,1) 0; 0 1 -A_old(2,1) 0; ...
    1 -A_old(3:4,1)' -1/A_old(5,1); -A_old(6,1) 0 -A_old(7,1) 1];
out.A_tilde=[1 0 -A_old(1,1) 0; 0 1 -A_old(2,1) 0; ...
    1 -A_old(3:4,1)' -1; -A_old(6,1) 0 -A_old(7,1) A_old(5,1)];
out.P=eye(size(out.A_tilde,1));
out.P(4,3)=theta_max(8,1);
out.A = out.P*out.A_tilde;
out.theta_max=theta_max; 

