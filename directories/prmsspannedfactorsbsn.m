function prms = prmsspannedfactorsbsn(mdsp)


%% Historical dynamics

%% 1) sigma_p

% 1.1) Mean reverting components (sSt)

% 1.1A) Initial value
sig_p.init        =  -2.5*eye(mdsp.nfct); 
% 1.1B) The lower bounds of the estimated parameters
sig_p.lwBd = -10*eye(mdsp.nfct) - .01* tril(ones(mdsp.nfct),-1);
% 1.1C) The upper bounds of the estimated parameters
sig_p.upBd = 2.5*eye(mdsp.nfct) + .01* tril(ones(mdsp.nfct),-1);
% 1.1D) Elements of the matrix sig different from zero.
sig_p.full = tril(ones(mdsp.nfct),0);
% 1.1E) Estimated elements of the matrix sig_p.
sig_p.est  = 1*tril(ones(mdsp.nfct),0);
% 1.1F) Distribution from which the priors are drawn.
sig_p.distr = 4* tril(ones(mdsp.nfct),0);
% 1.1G) First parameter of the prior distribution.
sig_p.alpha = sig_p.init;
% 1.1H) Second parameter of the prior distribution.
sig_p.beta  = eye(mdsp.nfct) + 0.0075*0.0075*tril(ones(mdsp.nfct),1);  
% 1.1I) tramsformation.
sig_p.trsf = eye(mdsp.nfct);

%% 2) phi_p

% 2A) Initial value


phi_p.init    =  0.9*eye(mdsp.nfct);
% 2B) The lower bounds of the estimated parameters
phi_p.lwBd    = 0*eye(mdsp.nfct) ...
    - tril(ones(mdsp.nfct),-1) - triu(ones(mdsp.nfct),1);
% 2C) The upper bounds of the estimated parameters
phi_p.upBd    = 1.5*eye(mdsp.nfct) ...
   + tril(ones(mdsp.nfct),-1) + triu(ones(mdsp.nfct),1);
% 2D) Elements of the parameter vector (matrix) different from zero.
phi_p.full    = ones(mdsp.nfct);
% 2E) Estimated elements of the parameter vector (matrix) .
phi_p.est     = 0*ones(mdsp.nfct);
% 2F) Distribution from which the priors are drawn.
phi_p.distr   = 4*ones(mdsp.nfct);
% 2G) First parameter of the prior distribution.
phi_p.alpha   =  phi_p.init; %0.95*eye(mdsp.nfct);
% 2H) Second parameter of the prior distribution.
phi_p.beta    = (0.1)*(0.1)*eye(mdsp.nfct) ...
    + (0.1)*(0.1)*tril(ones(mdsp.nfct),-1) +(0.1)*(0.1)*triu(ones(mdsp.nfct),1);  % Chib - Ergachev
% 2I) tramsformation.
phi_p.trsf = zeros(mdsp.nfct);

%% 3) c_p

% 3A) The initial value of the parameters

c_p.init       =    zeros(mdsp.nfct,1);
% 3B) The lower bounds of the estimated parameters
c_p.lwBd       =  -.0*ones(mdsp.nfct,1);
% 3C) The upper bounds of the estimated parameters
c_p.upBd       =  .03 *ones(mdsp.nfct,1);
% 3D) Elements of the parameter vector (matrix) different from zero.
c_p.full       =  ones(mdsp.nfct,1);
% 3E) Elements of the parameter vector (matrix) estimated.
c_p.est        =  0*ones(mdsp.nfct,1);
% 3F) The distribution from which the priors are drawn.
c_p.distr      =  4*ones(mdsp.nfct,1);
% 3G) The first parameter of the prior distribution.
c_p.alpha      =  c_p.init;
% 3H) The Second parameter of the prior distribution.
c_p.beta       =  ones(mdsp.nfct,1);
% 3I) tramsformation.
c_p.trsf = zeros(mdsp.nfct,1);


%% Risk neutral dynamics


%% 1) sig_q

% 1.1) Mean reverting components (sSt)

% 1.1A) Initial value
sig_q.init        =  -2.5*eye(mdsp.nsrf); 
% 1.1B) The lower bounds of the estimated parameters
sig_q.lwBd = -10*eye(mdsp.nsrf) - .01* tril(ones(mdsp.nsrf),-1);
% 1.1C) The upper bounds of the estimated parameters
sig_q.upBd = 2.5*eye(mdsp.nsrf) + .01* tril(ones(mdsp.nsrf),-1);
% 1.1D) Elements of the matrix sig different from zero.
sig_q.full = tril(ones(mdsp.nsrf),0);
% 1.1E) Estimated elements of the matrix sig_q.
sig_q.est  = 0*tril(ones(mdsp.nsrf),0);
% 1.1F) Distribution from which the priors are drawn.
sig_q.distr = 4* tril(ones(mdsp.nsrf),0);
% 1.1G) First parameter of the prior distribution.
sig_q.alpha = sig_q.init;
% 1.1H) Second parameter of the prior distribution.
% sig_q.beta  = 1*eye(mdsp.nsrf) +  0.1*tril(ones(mdsp.nsrf),-1);
sig_q.beta  = eye(mdsp.nsrf) + 0.0075*0.0075*tril(ones(mdsp.nsrf),1);  
% 1.1I) tramsformation.
sig_q.trsf = eye(mdsp.nsrf);

%% 2) phi_q

% 2A) Initial value


phi_q.init    =  0.9*eye(mdsp.nsrf);
phi_q.init(2,2) = 0.65; 
phi_q.init(4,4) = 0.75; 
% 2B) The lower bounds of the estimated parameters
phi_q.lwBd    = 0*eye(mdsp.nsrf) ...
    - tril(ones(mdsp.nsrf),-1) - triu(ones(mdsp.nsrf),1);
% 2C) The upper bounds of the estimated parameters
phi_q.upBd    = 1.5*eye(mdsp.nsrf) ...
   + tril(ones(mdsp.nsrf),-1) + triu(ones(mdsp.nsrf),1);
% 2D) Elements of the parameter vector (matrix) different from zero.
phi_q.full    = eye(mdsp.nsrf);
% 2E) Estimated elements of the parameter vector (matrix) .
phi_q.est     = eye(mdsp.nsrf);
% 2F) Distribution from which the priors are drawn.
phi_q.distr   = 4*ones(mdsp.nsrf);
% 2G) First parameter of the prior distribution.
phi_q.alpha   =  phi_q.init; %0.95*eye(mdsp.nsrf);
% 2H) Second parameter of the prior distribution.
phi_q.beta    = (0.1)*(0.1)*eye(mdsp.nsrf) ...
    + (0.1)*(0.1)*tril(ones(mdsp.nsrf),-1) +(0.1)*(0.1)*triu(ones(mdsp.nsrf),1);  % Chib - Ergachev
% 2I) tramsformation.
phi_q.trsf = zeros(mdsp.nsrf);

%% 3) c_q

% 3A) The initial value of the parameters

c_q.init =    zeros(mdsp.nsrf,1);
% 3B) The lower bounds of the estimated parameters
c_q.lwBd       =  -.0*ones(mdsp.nsrf,1);
% 3C) The upper bounds of the estimated parameters
c_q.upBd       =  .03 *ones(mdsp.nsrf,1);
% 3D) Elements of the parameter vector (matrix) different from zero.
c_q.full       =  ones(mdsp.nsrf,1);
% 3E) Elements of the parameter vector (matrix) estimated.
c_q.est        =  0*ones(mdsp.nsrf,1);
% 3F) The distribution from which the priors are drawn.
c_q.distr      =  4*ones(mdsp.nsrf,1);
% 3G) The first parameter of the prior distribution.
c_q.alpha      =  c_q.init;
% 3H) The Second parameter of the prior distribution.
c_q.beta       =  ones(mdsp.nsrf,1);
% 3I) tramsformation.
c_q.trsf = zeros(mdsp.nsrf,1);

%%  rho_0

% A) The initial value of the parameters

rho_0.init  =    zeros(mdsp.nts,1);
% B) The lower bounds of the estimated parameters
rho_0.lwBd  =  -1*ones(mdsp.nts,1);
% C) The upper bounds of the estimated parameters
rho_0.upBd  =  1 *ones(mdsp.nts,1);
% D) Elements of the parameter vector (matrix) different from zero.
rho_0.full  =  ones(mdsp.nts,1);
% E) Elements of the parameter vector (matrix) estimated.
rho_0.est   =  1*ones(mdsp.nts,1);
% F) The distribution from which the priors are drawn.
rho_0.distr =  4*ones(mdsp.nts,1);
% G) The first parameter of the prior distribution.
rho_0.alpha =  rho_0.init;
% H) The Second parameter of the prior distribution.
rho_0.beta  =  ones(mdsp.nts,1);
% I) tramsformation.
rho_0.trsf  = zeros(mdsp.nts,1);


%% rho_1

% A) The initial value of the parameters

rho_1.init       =    ones(mdsp.nts, mdsp.nsrf);
rho_1.init(1,3:4)       =    0;
% B) The lower bounds of the estimated parameters
rho_1.lwBd       =  -.0*ones(mdsp.nts, mdsp.nsrf);
% C) The upper bounds of the estimated parameters
rho_1.upBd       =  1 *ones(mdsp.nts, mdsp.nsrf);
% D) Elements of the parameter vector (matrix) different from zero.
rho_1.full       =  ones(mdsp.nts, mdsp.nsrf);
% E) Elements of the parameter vector (matrix) estimated.
rho_1.est        =  0*ones(mdsp.nts, mdsp.nsrf);
% F) The distribution from which the priors are drawn.
rho_1.distr      =  4*ones(mdsp.nts, mdsp.nsrf);
% G) The first parameter of the prior distribution.
rho_1.alpha      =  rho_1.init;
% H) The Second parameter of the prior distribution.
rho_1.beta       =  ones(mdsp.nts, mdsp.nsrf);
% I) tramsformation.
rho_1.trsf       =  zeros(mdsp.nts, mdsp.nsrf);


%% 6) sig_ylds
% switch mdsp.sig_ylds % Choose the function of the meas errors and how many parameters to estimate
%     case  'single'
%         sig_ylds.init        =  zeros(mdsp.nts,1);
%         sig_ylds.init(:,1)       = -1;
%         % 6B) The lower bounds of the estimated parameters
%         sig_ylds.lwBd   =  -5*ones(mdsp.nts,1);
%         % 6C) The upper bounds of the estimated parameters
%         sig_ylds.upBd   =   5*ones(mdsp.nts,1);
%                 % 6D) Elements of the parameter vector (matrix) different from zero.
%         sig_ylds.full        =   ones(mdsp.nts,1);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sig_ylds.est         =   0*ones(mdsp.nts,1);
%         % 6F) The distribution from which the priors are drawn.
%         sig_ylds.distr       =   4*ones(mdsp.nts,1);
%         % 6G) The first parameter of the prior distribution.
%         sig_ylds.alpha       =  sig_ylds.init;
%         %         sig_ylds.alpha(:,1)  =  sig_ylds.init(:,1);
%         % 6H) The Second parameter of the prior distribution.
%         sig_ylds.beta        = 1*ones(mdsp.nts,1);
%         % 6I) tramsformation.
%         sig_ylds.trsf            = ones(mdsp.nts,1);
%     case  'full'
%         % 6A) The initial value of the parameters
%         sig_ylds.init    =  .01*eye(mdsp.nts);
%         % 6B) The lower bounds of the estimated parameters
%         sig_ylds.lwBd    =  .00001*eye(mdsp.nts);
%         % 6C) The upper bounds of the estimated parameters
%         sig_ylds.upBd    =  1000*eye(mdsp.nts);
%         % 6D) Elements of the parameter vector (matrix) different from zero.
%         sig_ylds.full    =   eye(mdsp.nts);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sig_ylds.est     =   0*eye(mdsp.nts);
%         % 6F) The distribution from which the priors are drawn.
%         sig_ylds.distr   =   3*eye(mdsp.nts);
%         % 6G) The first parameter of the prior distribution.
%         sig_ylds.alpha   =  .1*eye(mdsp.nts);
%         % 6H) The Second parameter of the prior distribution.
%         sig_ylds.beta    =  .1*eye(mdsp.nts);
%         % 6I) tramsformation.
%         sig_ylds.trsf    = zeros(mdsp.nts);    
%     otherwise
% end



% ------------------------------------------------------- %

% fullPrms EstPrms full2Est
[full.sig_p est.sig_p estBarsName{1} full2est.sig_p vec dim.sig_p] = paramssubf(sig_p,...
    [],[],[],[],[],[],[],[],[],{'sig_p_'});
dim.indSig_p     = dim.sig_p.full;
dim.indOptim{1}    = dim.sig_p.est;
blockName{1}       = 'sig_p';

[full.phi_p est.phi_p estBarsName{2} full2est.phi_p vec dim.phi_p] = paramssubf(phi_p,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,...
    vec.bayes,vec.trsf,{'phi_p_'});
dim.indPhi_p        = dim.indSig_p  + dim.phi_p.full;
dim.indOptim{2}     = dim.indOptim{1} + dim.phi_p.est;
blockName{2}        = 'phi_p';

[full.c_p est.c_p estBarsName{3} full2est.c_p vec dim.c_p] = paramssubf(c_p,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'c_p_'});
dim.indC_p          = dim.indPhi_p + dim.c_p.full;
dim.indOptim{3}     = dim.indOptim{2} + dim.c_p.est;
blockName{3}        = 'c_p';

% fullPrms EstPrms full2Est
[full.sig_q est.sig_q estBarsName{4} full2est.sig_q vec dim.sig_q] = paramssubf(sig_q,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,...
    vec.bayes,vec.trsf,{'sig_q_'});
dim.indSig_q      = dim.indC_p + dim.sig_q.full;
dim.indOptim{4}     = dim.indOptim{3} + dim.sig_q.est ;
blockName{4}        = 'sig_q';

[full.phi_q est.phi_q estBarsName{5} full2est.phi_q vec dim.phi_q] = paramssubf(phi_q,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,...
    vec.bayes,vec.trsf,{'phi_q'});
dim.indPhi_q        = dim.indSig_q  + dim.phi_q.full;
dim.indOptim{5}     = dim.indOptim{4} + dim.phi_q.est;
blockName{5}        = 'phi_q';

[full.c_q est.c_q estBarsName{6} full2est.c_q vec dim.c_q] = paramssubf(c_q,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'c_q_'});
dim.indC_q          = dim.indPhi_q + dim.c_q.full;
dim.indOptim{6}     = dim.indOptim{5} + dim.c_q.est;
blockName{6}        = 'c_q';


[full.rho_0 est.rho_0 estBarsName{7} full2est.rho_0 vec dim.rho_0] = paramssubf(rho_0,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'rho_0_'});
dim.indRho_0        = dim.indC_q + dim.rho_0.full;
dim.indOptim{7}     = dim.indOptim{6} + dim.rho_0.est;
blockName{7}        = 'rho_0';

[full.rho_1 est.rho_1 estBarsName{8} full2est.rho_1 vec dim.rho_1] = paramssubf(rho_1,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'rho_1_'});
dim.indRho_1        = dim.indRho_0 + dim.rho_1.full;
dim.indOptim{8}     = dim.indOptim{7} + dim.rho_1.est;
blockName{8}        = 'rho_1';

% [full.sig_ylds est.sig_ylds estBarsName{9} full2est.sig_ylds vec dim.sig_ylds] ...
%     = paramssubf(sig_ylds,vec.full2est,...
%     vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
%     vec.estName,vec.bayes,vec.trsf,{'sig_ylds_'});
% dim.indSig_ylds = dim.indRho_1 + dim.sig_ylds.full;
% dim.indOptim{9}     = dim.indOptim{8} + dim.sig_ylds.est;
% blockName{9}        = 'sig_ylds';


% Now determine which elements of the full parameter vector are actually
% estimated
vec.est2full = (1:numel(vec.full))';
if ~isempty(vec.full2est) 
    for j = 1:numel(vec.full2est)
        ind(j) = find(vec.est2full==vec.full2est(j)); 
    end
    vec.est2full(ind) = [];
end

% Convert for all parameters the mean and standard deviation to the
% stantard components of the pdf.
bayes = paramspriors(vec.bayes);
vec.bayes(:,2:3) = bayes;
% now define what is the output
prms.dim     = dim;
prms.vec     = vec;
prms.full    = full;
