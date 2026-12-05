function prms = setpriorsVar(mdsp)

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
sSt.lwBd = -5*eye(mdsp.statVar) - 1* tril(ones(mdsp.statVar),-1);
% 1.1C) The upper bounds of the estimated parameters
sSt.upBd = 3*eye(mdsp.statVar) + 1 * tril(ones(mdsp.statVar),-1);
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
sSt.beta  = eye(mdsp.statVar) +  0.01*tril(ones(mdsp.statVar),1);  % CHIB ERGASHEV
% 1.1I) tramsformation.
sSt.trsf = eye(mdsp.statVar); 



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
phi.alpha(mdsp.stationary_rFactors>0,mdsp.stationary_rFactors>0) = .9*eye(sum(mdsp.stationary_rFactors>0)); 
% phi.alpha(1:mdsp.n_stat_urf,1:mdsp.n_stat_urf)    = 1*eye(mdsp.n_stat_urf); 
% phi.alpha(2,2) = 1;
% 2H) Second parameter of the prior distribution.
% phi.beta    = (0.5)*eye(mdsp.statVar) ...
%     + (0.5)*tril(ones(mdsp.statVar),-1) +(0.5)*triu(ones(mdsp.statVar),1);  % Chib - Ergachev
phi.beta    = 0*phi.init;  
% phi.beta(1:mdsp.statStationaryNoLags,:) =  mdsp.se;  
diagVarB  = diag(diag(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf)));
trilVarB  = tril(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),-1);
triuVarB  = triu(mdsp.varb(1:mdsp.n_stat_lagged_urf,1:mdsp.n_stat_lagged_urf),1);
lowVarB   = mdsp.varb(mdsp.n_stat_lagged_urf+1:end,1:mdsp.n_stat_lagged_urf);
jphi = mdsp.lambda*[diagVarB+ (mdsp.xsi)*trilVarB+ (mdsp.xsi)*triuVarB;
    (mdsp.xsi)*lowVarB]/(1^(2*mdsp.lambda1));
for j = 2:mdsp.lags
    jphi = [jphi ...
        mdsp.lambda*[diagVarB+ (mdsp.xsi)*trilVarB+ (mdsp.xsi)*triuVarB;
        (mdsp.xsi)*lowVarB]/(j^(2*mdsp.lambda1))];
end

diagVarB  = diag(diag(mdsp.varb(mdsp.n_stat_lagged_urf+1:end,mdsp.n_stat_lagged_urf+1:end)));
trilVarB  = tril(mdsp.varb(mdsp.n_stat_lagged_urf+1:end,mdsp.n_stat_lagged_urf+1:end),-1);
triuVarB  = triu(mdsp.varb(mdsp.n_stat_lagged_urf+1:end,mdsp.n_stat_lagged_urf+1:end),1);
jPhiLow     = mdsp.lambda*diagVarB+mdsp.xsi*(trilVarB+triuVarB)/(1^(2*mdsp.lambda1));
jphi = [jphi [abs(mdsp.phi(1:mdsp.n_stat_lagged_urf,end-mdsp.oneLag+1:end)); jPhiLow]];
phi.beta(mdsp.stationary_rFactors>0,:) = jphi; 

clear ind 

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
muSt.lwBd       =  -.1*ones(mdsp.statVar,1);
% 3C) The upper bounds of the estimated parameters
muSt.upBd       =  .1 *ones(mdsp.statVar,1);
% 3D) Elements of the parameter vector (matrix) different from zero.
muSt.full       =  ones(mdsp.statVar,1);
% 3E) Elements of the parameter vector (matrix) estimated.
muSt.est        =  0*ones(mdsp.statVar,1);
muSt.est(mdsp.stationary_rFactors>0,:)        =  1; 
% muSt.est(end-mdsp.oneLag+1:end,:)        =  1; 
% 3F) The distribution from which the priors are drawn.
muSt.distr      =  4*ones(mdsp.statVar,1);
% 3G) The first parameter of the prior distribution.
muSt.alpha      =  0*muSt.init;
% 3H) The Second parameter of the prior distribution.
muSt.beta       =  (.01)^2*ones(mdsp.statVar,1);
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
xSt0.est        = 1*ones(mdsp.statVar,1);
% 4.1F) The distribution from which the priors are drawn.
xSt0.distr      = 4*ones(mdsp.statVar,1);
% 4.1G) The first parameter of the prior distribution.
xSt0.alpha      = xSt0.init;
% 4.1H) The Second parameter of the prior distribution.
xSt0.beta       = .03*.03*ones(mdsp.statVar,1); % CE
% 4.1I) tramsformation.
xSt0.trsf       = 0*ones(mdsp.statVar,1);



% ------------------------------------------------------- %
% fullPrms EstPrms full2Est
[full.sSt est.sSt estBarsName{1} full2est.sSt vec dim.sSt] = paramssubf(sSt,...
    [],[],[],[],[],[],[],[],[],{'SigmaSt'});
dim.indSSt         = dim.sSt.full;
dim.indOptim{1}    = dim.sSt.est;
blockName{1}       = 'sigmaSt';


[full.phi est.phi estBarsName{2} full2est.phi vec dim.phi] = paramssubf(phi,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,...
    vec.bayes,vec.trsf,{'phi'});
dim.indPhi      = dim.indSSt  + dim.phi.full;
dim.indOptim{2}    = dim.indOptim{1} + dim.phi.est;
blockName{2}   = 'phi';

[full.muSt est.muSt estBarsName{3} full2est.muSt vec dim.muSt] = paramssubf(muSt,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'muSt'});
dim.indMuSt          = dim.indPhi + dim.muSt.full;
dim.indOptim{3}    = dim.indOptim{2} + dim.muSt.est;
blockName{3}   = 'muSt';


[full.xSt0 est.xSt0 estBarsName{4} full2est.xSt0 vec dim.xSt0] = paramssubf(xSt0,vec.full2est,...
    vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,...
    vec.estName,vec.bayes,vec.trsf,{'xSt0_'});
dim.indXSt0         = dim.indMuSt + dim.xSt0.full;
dim.indOptim{4}    = dim.indOptim{3} + dim.xSt0.est;
blockName{4}   = 'xSt0';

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