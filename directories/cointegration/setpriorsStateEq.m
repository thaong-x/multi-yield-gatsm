function prms = setpriorsStateEq(mdsp)

%%  Description of the function
% The function sets the prior for the following affine model
% Add description:
% Description of the distributions:
%   "1" corresponds to the Beta Distribution
%   "2" corresponds to the Gamma Distribution
%   "3" corresponds to the Inverted Gamma Distribution
%   "4" corresponds to the Gaussian Distribution
%   "5" corresponds to the Uniform Distribution


%% TO ADD:
% 1) An option if the user provides its own priors ?
% ============================= Inputs  ================================ %%

%% 1) Sigma (S)

% 1.1) Mean reverting components (sSt)

% 1.1A) Initial value
sSt.init        = 1*mdsp.sig; 
sSt.init(diag(mdsp.stationary_rFactors)>0)        = (log(100*diag(sSt.init(mdsp.stationary_rFactors>0,mdsp.stationary_rFactors>0)))) ;

% 1.1B) The lower bounds of the estimated parameters
sSt.lwBd = -5*eye(mdsp.statVar) - .1* tril(ones(mdsp.statVar),-1);
% 1.1C) The upper bounds of the estimated parameters
sSt.upBd = 3*eye(mdsp.statVar) + .1 * tril(ones(mdsp.statVar),-1);
% 1.1D) Elements of the matrix Sigma different from zero.
sSt.full  = zeros(mdsp.statVar);
sSt.full(mdsp.stationary_rFactors>0,mdsp.stationary_rFactors>0)  = 1*tril(ones(mdsp.n_stat_f),0);
% 1.1E) Estimated elements of the matrix sSt.
sSt.est  = zeros(mdsp.statVar);
sSt.est(mdsp.stationary_rFactors>0,mdsp.stationary_rFactors>0)  = 1*tril(ones(mdsp.n_stat_f),0);
% 1.1F) Distribution from which the priors are drawn.
sSt.distr = 4* tril(ones(mdsp.statVar),0);
% 1.1G) First parameter of the prior distribution.
sSt.alpha = 0*sSt.distr;% -2.5*eye(mdsp.statVar);%sSt.init;
% 1.1H) Second parameter of the prior distribution.
sSt.beta  = eye(mdsp.statVar) +  0.0001*tril(ones(mdsp.statVar),1);  % CHIB ERGASHEV
% 1.1I) tramsformation.
sSt.trsf = eye(mdsp.statVar); 


% 1.2) Random walks (sRw)
% 1.2A) The initial value of the parameters
% sRw.init = -6*eye(mdsp.untitVar);
sRw.init = diag(log(100*mdsp.sigStTrends));
% 1.2B) The lower bounds of the estimated parameters
sRw.lwBd = -10*eye(mdsp.untitVar);
% 1.2C) The upper bounds of the estimated parameters
sRw.upBd = .5*eye(mdsp.untitVar);
% 1.2D) Elements of the parameter vector (matrix) different from zero.
sRw.full = 1*eye(mdsp.untitVar);
% 1.2E) Elements of the parameter vector (matrix) estimated.
sRw.est  = 0*eye(mdsp.untitVar);
% 1.2F) The distribution from which the priors are drawn.
sRw.distr = 4*eye(mdsp.untitVar);
% 1.2G) The first parameter of the prior distribution.
sRw.alpha =sRw.init;
% 1.2H) The Second parameter of the prior distribution.
sRw.beta  = (0.01)*eye(mdsp.untitVar);
% 1.2I) tramsformation.
sRw.trsf = eye(mdsp.untitVar);


%% 2) phi (phi)

% 2A) Initial value
phi.init    = mdsp.phi;  
try
phi.init(1:mdsp.n_extra_macro,mdsp.phi_constraint(1,:)>0) = 0; 
catch
end
% 2B) The lower bounds of the estimated parameters
phi.lwBd    = 0*phi.init; 
phi.lwBd(mdsp.stationary_rFactors>0,:)    = -5; %*abs(phi.init(mdsp.stationary_rFactors>0,:));
try
    phi.lwBd(1:mdsp.n_extra_macro,mdsp.phi_constraint(1,:)>0) = 0; 
catch
end
% 2C) The upper bounds of the estimated parameters
phi.upBd    = 0*phi.init; 
phi.upBd(mdsp.stationary_rFactors>0,:)    = 5; %*abs(phi.init(mdsp.stationary_rFactors>0,:));
try
    phi.upBd(1:mdsp.n_extra_macro,mdsp.phi_constraint(1,:)>0) = 0; 
catch
end
% 2D) Elements of the parameter vector (matrix) different from zero.
phi.full    = ones(mdsp.statVar);
% 2E) Estimated elements of the parameter vector (matrix) .
phi.est    = 0*phi.init;
phi.est(mdsp.stationary_rFactors>0,:)     = 1;
phi.est(1:mdsp.n_stat_lagged_urf,end-mdsp.oneLag+1:end) = 0; 
try
    phi.est(1:mdsp.n_extra_macro,mdsp.phi_constraint(1,:)>0) = 0; 
catch
end
% phi.est(1:2,[3:5,8:10,13:15,18:20,23:25,28:30,33:35,38:40,43:45,48:50,53:55,58:60,63:65]) = 0; 
% 2F) Distribution from which the priors are drawn. 
phi.distr    = 0*ones(mdsp.statVar);
phi.distr(mdsp.stationary_rFactors>0,:)     = 4;
% 2G) First parameter of the prior distribution.
phi.alpha   =  0*phi.init;
% phi.alpha(1:mdsp.n_stat_urf,1:mdsp.n_stat_urf)    = 1*eye(mdsp.n_stat_urf); 
% phi.alpha(2,2) = 1;
% 2H) Second parameter of the prior distribution.
% phi.beta    = (0.5)*eye(mdsp.statVar) ...
%     + (0.5)*tril(ones(mdsp.statVar),-1) +(0.5)*triu(ones(mdsp.statVar),1);  % Chib - Ergachev
phi.beta    = 0*phi.init;  
phi.beta    = 0*phi.init;  
% phi.beta(1:mdsp.statStationaryNoLags,:) =  mdsp.se;  
j = 1; 
jphi = mdsp.lambda*[diag(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf))/(j^2)+tril(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),-1)/(mdsp.xsi*j^2)+triu(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),1)/(mdsp.xsi*j^2); 
        mdsp.varb(mdsp.n_stat_lagged_urf+1:end,1:mdsp.n_stat_lagged_urf)/(mdsp.xsi*j^2)]; 
for j = 2:mdsp.lags 
    jphi = [jphi ...
        mdsp.lambda*[diag(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf))/(j^2)+tril(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),-1)/(mdsp.xsi*j^2)+triu(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),1)/(mdsp.xsi*j^2); 
        mdsp.varb(mdsp.n_stat_lagged_urf+1:end,1:mdsp.n_stat_lagged_urf)/(mdsp.xsi*j^2)]];
%     jphi = [jphi mdsp.lambda*diag(diag(mdsp.varb))/(j^2)+mdsp.lambda*tril(mdsp.varb,-1)/(mdsp.xsi*j^2)+mdsp.lambda*triu(mdsp.varb,1)/(mdsp.xsi*j^2)];
end   
 

jphi =  [jphi [ones(mdsp.n_stat_lagged_urf,mdsp.oneLag); mdsp.varb(mdsp.n_stat_lagged_urf+1:end,mdsp.n_stat_lagged_urf+1:end)]]; 
phi.beta(mdsp.stationary_rFactors>0,:) = jphi; 
% phi.beta(mdsp.stationary_rFactors>0,:) =  mdsp.se;
% ind = 1*((abs(phi.alpha(1:mdsp.n_stat_urf,:))./mdsp.se)>1.64);  
% phi.init(1:mdsp.n_stat_urf,:) = phi.init(1:mdsp.n_stat_urf,:).*ind + .00000001*phi.init(1:mdsp.n_stat_urf,:).*(1-ind); 
% ind = 1*((abs(phi.alpha(1:mdsp.n_stat_urf,:))./mdsp.se)>1.96); 
% phi.alpha(1:mdsp.n_stat_urf,:) = phi.alpha(1:mdsp.n_stat_urf,:).*ind; 
% phi.beta(1:mdsp.n_stat_urf,:) = mdsp.se.*ind + .0001*(1-ind); 
clear ind 
% 
% phi.beta(1:mdsp.n_stat_urf,:) =  mdsp.se;
% for j = 2:mdsp.lags
%     phi.beta(1:mdsp.n_stat_urf,(j-1)*mdsp.n_stat_urf+1:(j)*mdsp.n_stat_urf) = ...
%         phi.beta(1:mdsp.n_stat_urf,1:mdsp.n_stat_urf)/j^2;
% end 

phi.trsf = zeros(mdsp.statVar);

%% 3) Mu

% 3A) The initial value of the parameters
muSt.init(mdsp.stationary_rFactors>0,:) =    mdsp.mu_lr(mdsp.stationary_rFactors>0,:);
% muSt.init(end-mdsp.oneLag+1:end,:) =    mdsp.mu_lr(end-mdsp.oneLag+1:end,:) ;
% muSt.init(1) = 0; 
% muSt.init(2) = 0; 
% muSt.init(4) = 0;
% muSt.init = [0.00612890460693679,-0.00130326211661564,0.00291768998251547,0.00527708733891375,-0.00554484595394966,0.00105085594222298]';
% 3B) The lower bounds of the estimated parameters
muSt.lwBd       =  -.5*ones(mdsp.statVar,1);
% 3C) The upper bounds of the estimated parameters
muSt.upBd       =  .5 *ones(mdsp.statVar,1);
% 3D) Elements of the parameter vector (matrix) different from zero.
muSt.full       =  ones(mdsp.statVar,1);
% 3E) Elements of the parameter vector (matrix) estimated.
muSt.est        =  0*ones(mdsp.statVar,1);
muSt.est(mdsp.stationary_rFactors>0,:)        =  1; 
muSt.est(1:mdsp.n_extra_macro) = 0; 
muSt.est(mdsp.n_extra_macro+2)     = 0;
% muSt.est(end-mdsp.oneLag+1:end,:)        =  1; 
% 3F) The distribution from which the priors are drawn.
muSt.distr      =  4*ones(mdsp.statVar,1);
% 3G) The first parameter of the prior distribution.
muSt.alpha      =  0*muSt.init;
% 3H) The Second parameter of the prior distribution.
muSt.beta       =  .001*ones(mdsp.statVar,1);
% 3I) tramsformation.
muSt.trsf = zeros(mdsp.statVar,1);
 

%% 4) Initial values

% 4.1) Mean reverting variables
% 4.1A) The initial value of the parameters
xSt0.init       = mdsp.xStationary0; 

% 4.1B) The lower bounds of the estimated parameters
xSt0.lwBd       = -1*ones(mdsp.statVar,1);

% 4.1C) The upper bounds of the estimated parameters
xSt0.upBd       = 1 *ones(mdsp.statVar,1);
 
% 4.1D) Elements of the parameter vector (matrix) different from zero.
xSt0.full       = ones(mdsp.statVar,1);
% 4.1E) Elements of the parameter vector (matrix) estimated.
xSt0.est        = 0*ones(mdsp.statVar,1);
% 4.1F) The distribution from which the priors are drawn.
xSt0.distr      = 4*ones(mdsp.statVar,1);
% 4.1G) The first parameter of the prior distribution.
xSt0.alpha      = xSt0.init;
% 4.1H) The Second parameter of the prior distribution.
xSt0.beta       = .03*.03*ones(mdsp.statVar,1); % CE
% 4.1I) tramsformation.
xSt0.trsf       = 0*ones(mdsp.statVar,1);


% 4.2) Random walks
% 4.2A) The initial value of the parameters
xRw0.init       = mdsp.xStTrends0; 

% xRw0.init   =     .015* ones(mdsp.untitVar,1);
% 4.2B) The lower bounds of the estimated parameters
xRw0.lwBd   =  -ones(mdsp.untitVar,1);
% 4.2C) The upper bounds of the estimated parameters
xRw0.upBd   =   ones(mdsp.untitVar,1);
% 4.2D) Elements of the parameter vector (matrix) different from zero.
xRw0.full  =    ones(mdsp.untitVar,1);
% 4.2E) Elements of the parameter vector (matrix) estimated.
xRw0.est   =    0*ones(mdsp.untitVar,1);
% 4.2F) The distribution from which the priors are drawn.
xRw0.distr  =   4*ones(mdsp.untitVar,1);
% 4.2G) The first parameter of the prior distribution.
xRw0.alpha  =   0*ones(mdsp.untitVar,1);
% 4.2H) The Second parameter of the prior distribution.
xRw0.beta   =  ones(mdsp.untitVar,1);
% 4.2I) tramsformation.
xRw0.trsf = 0*ones(mdsp.untitVar,1);

%% 5) TV : cointegration vector

% 4.2A) The initial value of the parameters
tv.init       = mdsp.tv; 
% xRw0.init   =     .015* ones(mdsp.untitVar,1);
% 4.2B) The lower bounds of the estimated parameters
tv.lwBd   =  -10*ones(size(tv.init));
% 4.2C) The upper bounds of the estimated parameters
tv.upBd   =   10*ones(size(tv.init));
% 4.2D) Elements of the parameter vector (matrix) different from zero.
tv.full  =    ones(size(tv.init));
% 4.2E) Elements of the parameter vector (matrix) estimated.
tv.est   =    mdsp.tv_estimate; 
% tv.est(end-mdsp.oneLag+1:end,1)   =1;
% 4.2F) The distribution from which the priors are drawn.
tv.distr  =   4*ones(size(tv.init));
% 4.2G) The first parameter of the prior distribution.
tv.alpha  =   tv.init;
% 4.2H) The Second parameter of the prior distribution.
tv.beta   =  .5*tv.est;
% 4.2I) tramsformation.
tv.trsf = 0*ones(size(tv.init));
% 
% %% 6) sigMeas
% % 6a) sigMeasConstr
% switch mdsp.sigmaMeas % Choose the function of the meas errors and how many parameters to estimate
%     case 'parabola'
%         % Function chosen:
%         % sigma(n,r)  = a(r) + a(r)*(1+b(r)*(n/N)*(1+c(r)*(n/N)))
%         % with: n = maturity, N = max(n), r = rating class,
%         % log(a(r)) ~ N(mu(a),sigma(a)),
%         % b(r) = - 1 + 2/(1+exp(-x(b))) , x(b) ~ N(0,1),
%         % c(r) = - 1 + 2/(1+exp(-x(c))) , x(c) ~ N(0,1).
%         % 6A) The initial value of the parameters
%         sigMeasConstr.init        =  zeros(3,mdsp.rating+1);
%         sigMeasConstr.init(1,:)   = -1;
% %         sigMeasConstr.init(2:end,:)   = -0;
%         % 6B) The lower bounds of the estimated parameters
%         sigMeasConstr.lwBd(1,:)   =  -5*ones(1,mdsp.rating+1);
%         sigMeasConstr.lwBd(2:3,:) =  -100*ones(2:3,mdsp.rating+1);
%         % 6C) The upper bounds of the estimated parameters
%         sigMeasConstr.upBd(1,:)   =   5*ones(1,mdsp.rating+1);
%         sigMeasConstr.upBd(2:3,:) =   100*ones(2:3,mdsp.rating+1); 
%                 % 6D) Elements of the parameter vector (matrix) different from zero.
%         sigMeasConstr.full        =   ones(3,mdsp.rating+1);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sigMeasConstr.est         =   ones(3,mdsp.rating+1);
%         % 6F) The distribution from which the priors are drawn.
%         sigMeasConstr.distr       =   4*ones(3,mdsp.rating+1);
%         % 6G) The first parameter of the prior distribution.
%         sigMeasConstr.alpha       =  sigMeasConstr.init;
%                 sigMeasConstr.alpha(:,1)  =  sigMeasConstr.init(:,1);
%         % 6H) The Second parameter of the prior distribution.
%         sigMeasConstr.beta        =   100*ones(3,mdsp.rating+1);
%         sigMeasConstr.beta(1,:)        = .5*ones(1,mdsp.rating+1);
%         % 6I) tramsformation.
%         sigMeasConstr.trsf            = ones(3,mdsp.rating+1);
%         sigMeasConstr.trsf(2:end,:)   = 2;
%         
%     case 'beta'
%         % Function chosen:
%         % sigma(n,r)  = a(r) + (n/(N+1))^(b(r))*(1-n/(N+1))^(c(r)-1)
%         % with: n = goes from 1:N, N = total number of yields, r = rating class,
%         % log(a(r)) ~ N(mu(a),sigma(a)),
%         % log(b(r)) ~ N(mu(b),sigma(b)),
%         % log(c(r)) ~ N(mu(c),sigma(c)).
%         % 6A) The initial value of the parameters
%         sigMeasConstr.init            =  zeros(3,mdsp.rating+1);
%         sigMeasConstr.init(1,:)       = -1;
%         sigMeasConstr.init(2:end,:)   = -1;
%         % 6B) The lower bounds of the estimated parameters
%         sigMeasConstr.lwBd(1,:)   =  -5*ones(1,mdsp.rating+1);
%         sigMeasConstr.lwBd(2:3,:) =  -15*ones(2:3,mdsp.rating+1);
%         % 6C) The upper bounds of the estimated parameters
%         sigMeasConstr.upBd(1,:)   =   5*ones(1,mdsp.rating+1);
%         sigMeasConstr.upBd(2:3,:) =   15*ones(2:3,mdsp.rating+1); 
%                 % 6D) Elements of the parameter vector (matrix) different from zero.
%         sigMeasConstr.full        =   ones(3,mdsp.rating+1);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sigMeasConstr.est         =   ones(3,mdsp.rating+1);
%         % 6F) The distribution from which the priors are drawn.
%         sigMeasConstr.distr       =   4*ones(3,mdsp.rating+1);
%         % 6G) The first parameter of the prior distribution.
%         sigMeasConstr.alpha       =  sigMeasConstr.init;
%         %         sigMeasConstr.alpha(:,1)  =  sigMeasConstr.init(:,1);
%         % 6H) The Second parameter of the prior distribution.
%         sigMeasConstr.beta             = .5*ones(3,mdsp.rating+1);
%         sigMeasConstr.beta(1,:)        = 2*ones(1,mdsp.rating+1);
%         % 6I) tramsformation.
%         sigMeasConstr.trsf            = ones(3,mdsp.rating+1);
%     case  'single'
%         sigMeasConstr.init        =  zeros(mdsp.rating+1,1);
%         sigMeasConstr.init(:,1)       = -1;
%         % 6B) The lower bounds of the estimated parameters
%         sigMeasConstr.lwBd   =  -5*ones(mdsp.rating+1,1);
%         % 6C) The upper bounds of the estimated parameters
%         sigMeasConstr.upBd   =   5*ones(mdsp.rating+1,1);
%                 % 6D) Elements of the parameter vector (matrix) different from zero.
%         sigMeasConstr.full        =   ones(mdsp.rating+1,1);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sigMeasConstr.est         =   ones(mdsp.rating+1,1);
%         % 6F) The distribution from which the priors are drawn.
%         sigMeasConstr.distr       =   4*ones(mdsp.rating+1,1);
%         % 6G) The first parameter of the prior distribution.
%         sigMeasConstr.alpha       =  sigMeasConstr.init;
%         %         sigMeasConstr.alpha(:,1)  =  sigMeasConstr.init(:,1);
%         % 6H) The Second parameter of the prior distribution.
%         sigMeasConstr.beta        = 1*ones(mdsp.rating+1,1);
%         % 6I) tramsformation.
%         sigMeasConstr.trsf            = ones(mdsp.rating+1,1);
%     case  'full'
%         % 6A) The initial value of the parameters
%         sigMeasConstr.init    =  .01*eye(mdsp.measVarConstr);
%         % 6B) The lower bounds of the estimated parameters
%         sigMeasConstr.lwBd    =  .00001*eye(mdsp.measVarConstr);
%         % 6C) The upper bounds of the estimated parameters
%         sigMeasConstr.upBd    =  1000*eye(mdsp.measVarConstr);
%         % 6D) Elements of the parameter vector (matrix) different from zero.
%         sigMeasConstr.full    =   eye(mdsp.measVarConstr);
%         % 6E) Elements of the parameter vector (matrix) estimated.
%         sigMeasConstr.est     =   1*eye(mdsp.measVarConstr);
%         % 6F) The distribution from which the priors are drawn.
%         sigMeasConstr.distr   =   3*eye(mdsp.measVarConstr);
%         % 6G) The first parameter of the prior distribution.
%         sigMeasConstr.alpha   =  .1*eye(mdsp.measVarConstr);
%         % 6H) The Second parameter of the prior distribution.
%         sigMeasConstr.beta    =  .1*eye(mdsp.measVarConstr);
%         % 6I) tramsformation.
%         sigMeasConstr.trsf    = zeros(mdsp.measVarConstr);    
%     otherwise
% end
% 
% 6A) The initial value of the parameters
sigMeasFree.init    =  -5*eye(mdsp.measVarFree);
% 6B) The lower bounds of the estimated parameters
sigMeasFree.lwBd    =  -10*eye(mdsp.measVarFree);
% 6C) The upper bounds of the estimated parameters
sigMeasFree.upBd    =  eye(mdsp.measVarFree);
% 6D) Elements of the parameter vector (matrix) different from zero.
sigMeasFree.full    =   eye(mdsp.measVarFree);
% 6E) Elements of the parameter vector (matrix) estimated.
sigMeasFree.est     =   1*eye(mdsp.measVarFree);
% 6F) The distribution from which the priors are drawn.
sigMeasFree.distr   =   4*eye(mdsp.measVarFree);
% 6G) The first parameter of the prior distribution.
sigMeasFree.alpha   =  -5*eye(mdsp.measVarFree);
% 6H) The Second parameter of the prior distribution.
sigMeasFree.beta    = 0.01*eye(mdsp.measVarFree);
% 6I) tramsformation
sigMeasFree.trsf    = 3*eye(mdsp.measVarFree);%% 7) B Meas eq.
% 7A) The initial value of the parameters
bMeas.init  =  zeros(mdsp.measVar,mdsp.stateVar);
% bMeas.init(1:mdsp.measVarNoError,1:mdsp.measVarNoError) = eye(mdsp.measVarNoError);
bMeas.init(1:mdsp.measVarNoError,1:mdsp.measVarNoError) = eye(mdsp.measVarNoError);

% 7B) The lower bounds of the estimated parameters
bMeas.lwBd  =  zeros(mdsp.measVar,mdsp.stateVar);

% 7C) The upper bounds of the stimated parameters
bMeas.upBd  =  zeros(mdsp.measVar,mdsp.stateVar);
% 7D) Elements of the parameter vector (matrix) different from zero.
bMeas.full  =  eye(mdsp.measVar,mdsp.stateVar);
% 7E) Elements of the parameter vector (matrix) estimated.
bMeas.est   =  zeros(mdsp.measVar,mdsp.stateVar);
% 7F) The distribution from which the priors are drawn.
bMeas.distr =  zeros(mdsp.measVar,mdsp.stateVar);
% 7G) The first parameter of the prior distribution.
bMeas.alpha =  zeros(mdsp.measVar,mdsp.stateVar);
% 7H) The Second parameter of the prior distribution.
bMeas.beta  =  zeros(mdsp.measVar,mdsp.stateVar);
% 7I) tramsformation.
bMeas.trsf =   zeros(mdsp.measVar,mdsp.stateVar);

%% 8) A Meas eq.
% 8A) The initial value of the parameters
aMeas.init  =  zeros(mdsp.measVar,1);
% aMeas.init(end) = mdsp.rr(1); 

% 8B) The lower bounds of the estimated parameters
aMeas.lwBd  =  zeros(mdsp.measVar,1);
% aMeas.lwBd(end,end) = -1;
% aMeas.lwBd([13 14],end) = -1;

% 8C) The upper bounds of the estimated parameters
aMeas.upBd  =  zeros(mdsp.measVar,1);
% aMeas.upBd(end,end) = 1;
% aMeas.upBd([13 14],end) = 1;

% 8D) Elements of the parameter vector (matrix) different from zero.
aMeas.full  =  ones(mdsp.measVar,1);
% 8E) Elements of the parameter vector (matrix) estimated.
aMeas.est   =  zeros(mdsp.measVar,1);
% aMeas.est(end,end) = 1;
% aMeas.est([13 14],end) = 1;


% 8F) The distribution from which the priors are drawn.
aMeas.distr =  zeros(mdsp.measVar,1);
% aMeas.distr(end,end) = 4;
% aMeas.distr([13 14],end) = 4;

% 8G) The first parameter of the prior distribution.
aMeas.alpha =  zeros(mdsp.measVar,1);
% aMeas.alpha(end,end) = 0;
% aMeas.alpha([13 14],end) = 0;

% 8H) The Second parameter of the prior distribution.
aMeas.beta  =  zeros(mdsp.measVar,1);
% aMeas.beta(end,end) = 1;
% aMeas.beta([13 14],end) = 1;

% 8I) tramsformation.
aMeas.trsf =   zeros(mdsp.measVar,1);




%% 9) A Meas Flex.
% 8A) The initial value of the parameters
aMeasFlex.init  =  1*ones(mdsp.measFlex,1);
% 8B) The lower bounds of the estimated parameters
aMeasFlex.lwBd  =  -10*ones(mdsp.measFlex,1);
% 8C) The upper bounds of the estimated parameters
aMeasFlex.upBd  =  10*ones(mdsp.measFlex,1);
% 8D) Elements of the parameter vector (matrix) different from zero.
aMeasFlex.full  =  ones(mdsp.measFlex,1);
% 8E) Elements of the parameter vector (matrix) estimated.
aMeasFlex.est   =  1*ones(mdsp.measFlex,1);
% 8F) The distribution from which the priors are drawn.
aMeasFlex.distr =  4*ones(mdsp.measFlex,1);
% 8G) The first parameter of the prior distribution.
aMeasFlex.alpha =  1*ones(mdsp.measFlex,1);
  % 8H) The Second parameter of the prior distribution.
aMeasFlex.beta  =  ones(mdsp.measFlex,1);

% 8I) tramsformation.
aMeasFlex.trsf =   zeros(mdsp.measFlex,1);



%% 10) B Meas Flex.
% 8A) The initial value of the parameters
bMeasFlex.init  =  ones(mdsp.measFlex,1);
% 8B) The lower bounds of the estimated parameters
bMeasFlex.lwBd  =  -10*ones(mdsp.measFlex,1);
% 8C) The upper bounds of the estimated parameters
bMeasFlex.upBd  =  10*ones(mdsp.measFlex,1);
% 8D) Elements of the parameter vector (matrix) different from zero.
bMeasFlex.full  =  ones(mdsp.measFlex,1);
% 8E) Elements of the parameter vector (matrix) estimated.
bMeasFlex.est   =  1*ones(mdsp.measFlex,1);
% 8F) The distribution from which the priors are drawn.
bMeasFlex.distr =  4*ones(mdsp.measFlex,1);
% 8G) The first parameter of the prior distribution.
bMeasFlex.alpha =  ones(mdsp.measFlex,1);
  % 8H) The Second parameter of the prior distribution.
bMeasFlex.beta  =  ones(mdsp.measFlex,1);
 
% 10I) tramsformation.
bMeasFlex.trsf =   zeros(mdsp.measFlex,1); 

% ------------------------------------------------------- %

% fullPrms EstPrms full2Est
[full.sSt est.sSt estBarsName{1} full2est.sSt vec dim.sSt] = paramssubf(sSt,...
    [],[],[],[],[],[],[],[],[],{'SigmaSt'});
dim.indSSt         = dim.sSt.full;
dim.indOptim{1}    = dim.sSt.est;
blockName{1}       = 'sigmaSt';

[full.sRw est.sRw estBarsName{2} full2est.sRw vec dim.sRw] = paramssubf(sRw,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'sigmaRw'});
dim.indSRw        = dim.indSSt  + dim.sRw.full;
dim.indOptim{2}  = dim.indOptim{1} + dim.sRw.est;
blockName{2}     = 'sigmaRw';

[full.phi est.phi estBarsName{3} full2est.phi vec dim.phi] = paramssubf(phi,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,...
    vec.bayes,vec.trsf,{'phi'});
dim.indPhi      = dim.indSRw  + dim.phi.full;
dim.indOptim{3}    = dim.indOptim{2} + dim.phi.est;
blockName{3}   = 'phi';
 
[full.muSt est.muSt estBarsName{4} full2est.muSt vec dim.muSt] = paramssubf(muSt,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'muSt'});
dim.indMuSt          = dim.indPhi + dim.muSt.full;
dim.indOptim{4}    = dim.indOptim{3} + dim.muSt.est;
blockName{4}   = 'muSt';

[full.xSt0 est.xSt0 estBarsName{6} full2est.xSt0 vec dim.xSt0] = paramssubf(xSt0,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'xSt0_'});
dim.indXSt0         = dim.indMuSt + dim.xSt0.full;
dim.indOptim{5}    = dim.indOptim{4} + dim.xSt0.est;
blockName{5}   = 'xSt0';

[full.xRw0 est.xRw0 estBarsName{6} full2est.xRw0 vec dim.xRw0] = paramssubf(xRw0,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'xRw0_'});
dim.indXRw0         = dim.indXSt0 + dim.xRw0.full;
dim.indOptim{6}    = dim.indOptim{5} + dim.xRw0.est;
blockName{6}   = 'xRw0';

[full.tv est.tv estBarsName{7} full2est.tv vec dim.tv] ...
    = paramssubf(tv,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'tv_'});
dim.indTv = dim.indXRw0 + dim.tv.full;
dim.indOptim{7}     = dim.indOptim{6} + dim.tv.est;
blockName{7}        = 'tv';

[full.sigMeasFree est.sigMeasFree estBarsName{8} full2est.sigMeasFree vec dim.sigMeasFree] ...
    = paramssubf(sigMeasFree,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'sigMeasFree_'});
dim.indSigMeasFree  = dim.indTv + dim.sigMeasFree.full;
dim.indOptim{8}     = dim.indOptim{7} + dim.sigMeasFree.est;
blockName{8}        = 'sigMeasFree';


[full.aMeas est.aMeas estBarsName{9} full2est.aMeas vec dim.aMeas] = paramssubf(aMeas,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'aMeas_'});
dim.indAMeas       = dim.indSigMeasFree + dim.aMeas.full;
dim.indOptim{9}   = dim.indOptim{8} + dim.aMeas.est;
blockName{9}   = 'aMeas';

[full.bMeas est.bMeas estBarsName{10} full2est.bMeas vec dim.bMeas] = paramssubf(bMeas,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'bMeas_'});
dim.indBMeas        = dim.indAMeas + dim.bMeas.full;
dim.indOptim{10}    = dim.indOptim{9} + dim.bMeas.est;
blockName{10}       = 'bMeas';


[full.aMeasFlex est.aMeasFlex estBarsName{11} full2est.aMeasFlex vec dim.aMeasFlex] = paramssubf(aMeasFlex,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'aMeasFlex_'});
dim.indAMeasFlex        = dim.indBMeas + dim.aMeasFlex.full;
dim.indOptim{11}    = dim.indOptim{10} + dim.aMeasFlex.est;
blockName{11}       = 'aMeasFlex';


[full.bMeasFlex est.bMeasFlex estBarsName{12} full2est.bMeasFlex vec dim.bMeasFlex] = paramssubf(bMeasFlex,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'bMeasFlex_'});
dim.indBMeasFlex        = dim.indAMeasFlex + dim.bMeasFlex.full;
dim.indOptim{12}    = dim.indOptim{11} + dim.bMeasFlex.est;
blockName{12}       = 'bMeasFlex';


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
end