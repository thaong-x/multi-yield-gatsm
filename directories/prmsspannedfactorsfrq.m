function prms = prmsspannedfactorsfrq(mdsp)

% sig_p -------------------------------------------------------------------
sig_p.init = -2.5*[tril(ones(mdsp.nurf-mdsp.nlocalunsp),0) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+mdsp.nsrf+mdsp.nlocalunsp);
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1), (mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+mdsp.nsrf+mdsp.nlocalunsp)
            zeros(mdsp.nsrf+mdsp.nlocalunsp,mdsp.nurf-mdsp.nlocalunsp) zeros(mdsp.nsrf+mdsp.nlocalunsp,(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones(mdsp.nsrf+mdsp.nlocalunsp),0)];                                % initial value in likelihood maximisation
%sig_p.lwBd = -10*eye(mdsp.nfct) - .01* tril(ones(mdsp.nfct),-1); % lower bounds
sig_p.lwBd = -100*[(ones((mdsp.nurf-mdsp.nlocalunsp))) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp))
            ones((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)];  
%sig_p.upBd = 2.5*eye(mdsp.nfct) + .01* tril(ones(mdsp.nfct),-1); % upper bounds
sig_p.upBd = 100*[(ones((mdsp.nurf-mdsp.nlocalunsp))) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp))
            ones((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)];     
sig_p.full = [(ones((mdsp.nurf-mdsp.nlocalunsp))) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp))
            ones((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)];                              % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
sig_p.est  = 0* [0*tril(ones((mdsp.nurf-mdsp.nlocalunsp)),0) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp))
            zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)];                          % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
sig_p.trsf = 0*[tril(ones((mdsp.nurf-mdsp.nlocalunsp)),0) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp))
            zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)]; 

        
        
% phi_p -------------------------------------------------------------------
phi_p.init = [ones((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp))]; % initial value in likelihood maximisation
phi_p.lwBd = -10*phi_p.init;   % lower bounds
phi_p.upBd = -phi_p.lwBd; % upper bounds
phi_p.full = phi_p.init;                                                         % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
phi_p.est  = 0*phi_p.init;                                                       % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
phi_p.trsf = 0*phi_p.init;


% c_p ---------------------------------------------------------------------
c_p.init = zeros((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1);    % initial value in likelihood maximisation
c_p.lwBd = -.0*ones((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1); % lower bounds
c_p.upBd = .03*ones((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1); % upper bounds
c_p.full = ones((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1);     % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
c_p.est  = 0*ones((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1);   % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
c_p.trsf = zeros((mdsp.nurf-mdsp.nlocalunsp)*mdsp.nlunsp + (mdsp.nsrf+mdsp.nlocalunsp),1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Risk-neutral dynamics (Q) of the principal components (see main file
% "main_sp_uns" for notations):
%
% P_t+1 = someColumnVector + someSquaredMatrix*P_t + sig_q*eps_3,t+1,
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% sig_q -------------------------------------------------------------------
% Even in the case with unspanned factors, sig_q is not estimated (so that
% sig_q.est = 0's). sig_q is in fact always considered a sub-part of sig_p.
% Therefore, the initial value sig_q.init is useless and can take any
% value.
sig_q.init = -2.5*eye(mdsp.nsrf);                               % initial value in likelihood maximisation
sig_q.lwBd = -100*eye(mdsp.nsrf) - .01*tril(ones(mdsp.nsrf),-1); % lower bounds
sig_q.upBd = 2.5*eye(mdsp.nsrf) + .01*tril(ones(mdsp.nsrf),-1); % upper bounds
sig_q.full = tril(ones(mdsp.nsrf),0);                           % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
sig_q.est  = 0*tril(ones(mdsp.nsrf),0);                         % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
sig_q.trsf = eye(mdsp.nsrf);

% It is not needed to specify anything for the phi matrix of the principal
% components under the Q measure. It is never used and never appears in the
% code.

% It is not needed to specify anything for the c vector of the principal
% components under the Q measure. It is never used and never appears in the
% code.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Risk-neutral dynamics (Q) of the latent factors (see main file
% "main_sp_uns" for notations):
%
% F_t+1 = c_q + phi_q*F_t + someLowerTriangularMatrix*eps_1,t+1,
%
%     -> See the "maximally flexible" model of:
%        Dai, Q. and K. J. Singleton. 2000."Specification analysis of
%        affine term structure models." Journal of Finance, vol. 55(5), pp.
%        1943-1978.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% It is not needed to specify anything for the sigma matrix of the latent
% factors under the Q measure. It is never used in the code. Rather, we
% use the recursions for the loadings two times: the first time we recover
% the right B loadings (which do not depend on sigma) and the second time
% we plug in a transformation of "sig_q" above given the B loadings just
% obtained.
 
% phi_q -------------------------------------------------------------------
% Stored as log(x); prms2mtrx maps x to ordered eigenvalues 0.999^j/(1+x)
% (cumulative product within each curve block). Same starting pattern
% (-5, -4.5, -4, ...) in every block. With nts = 1 identical to before.
phi_q.init = zeros(mdsp.nsrf);
blockStart = [1, mdsp.nsrf_bestRating + 1 + (0:mdsp.nts-2)*mdsp.nsrf_otherRatings];
blockEnd   = [blockStart(2:end)-1, mdsp.nsrf];
for s = 1:numel(blockStart)
    for jj = 0:(blockEnd(s)-blockStart(s))
        phi_q.init(blockStart(s)+jj, blockStart(s)+jj) = -5 + .5*jj;
    end
end

for i=1:mdsp.nsrf
    phi_q.lwBd(i,i)      = -15; % lower bound
    phi_q.upBd(i,i)      = 0;   % upper bound
end

% phi_q.upBd      = -.001*eye(mdsp.nsrf); % upper bounds
phi_q.full      = eye(mdsp.nsrf);                                                        % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
phi_q.est       = eye(mdsp.nsrf);                                                        % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
phi_q.trsf      = eye(mdsp.nsrf);


% c_q ---------------------------------------------------------------------
c_q.init = zeros(mdsp.nsrf,1);     % initial value in likelihood maximisation
% c_q is not estimated: the k_inf's (one per curve) are concentrated out in
% "concentratekinf.m". The former "c_q.init(4) = 1 % TO DEBUG" grew c_q to
% 4 elements when nsrf = 3 and has been removed.
c_q.lwBd = -1*ones(mdsp.nsrf,1); % lower bounds
c_q.upBd = 1*ones(mdsp.nsrf,1);  % upper bounds
c_q.full = ones(mdsp.nsrf,1);      % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
c_q.est  = 0*ones(mdsp.nsrf,1);    % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
% c_q.est(1) = 1; 
% c_q.est(4) = 1; 
c_q.trsf = zeros(mdsp.nsrf,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Risk-neutral dynamics (Q) of the short rate (see main file "main_sp_uns"
% for notations):
%
% r_t = rho_0 + rho_1*F_t,
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% rho_0 -------------------------------------------------------------------
rho_0.init = 0.0*ones(mdsp.nts,1);    % initial value in likelihood maximisation
% rho_0.init = mdsp.rho_0; 
rho_0.lwBd = 00*ones(mdsp.nts,1);   % lower bounds
rho_0.upBd = 100*ones(mdsp.nts,1); % upper bounds
rho_0.full = ones(mdsp.nts,1);     % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
rho_0.est  = 0*ones(mdsp.nts,1);   % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
rho_0.trsf = zeros(mdsp.nts,1);

% rho_1 -------------------------------------------------------------------
% for 1 nts: rho_1 = [1 1 1]
% for 2 nts: rho_1 = [1 1 1 0 0 0; 1 1 1 1 1 1]
% for 3 nts: rho_1 = [1 1 1 0 0 0 0 0 0; 1 1 1 1 1 1 0 0 0; 1 1 1 1 1 1 1 1 1]
rho_1.init = 0*ones(mdsp.nts,mdsp.nsrf)'; 
rho_1.init(1:mdsp.nsrf_bestRating, 1) = 1;
for i = 2:mdsp.nts
    rho_1.init(1:(mdsp.nsrf_bestRating + (i-1)*mdsp.nsrf_otherRatings),i) = 1;
end
rho_1.lwBd = -2*ones(mdsp.nts,mdsp.nsrf)'; % lower bounds
rho_1.upBd = 2*ones(mdsp.nts,mdsp.nsrf)';    % upper bounds
rho_1.full = ones(mdsp.nts,mdsp.nsrf)';      % indicate with 1's the cells of the matrix that are not "empty" (or irrelevant)
rho_1.est  = zeros(mdsp.nts,mdsp.nsrf)';    % indicate with 1's the elements that are estimated IN THE SECOND STEP (JOINT MAXIMUM LIKELIHOOD ESTIMATION)
rho_1.trsf = zeros(mdsp.nts,mdsp.nsrf)';

% sig_ylds ----------------------------------------------------------------
% switch mdsp.sig_ylds % Choose the function of the meas errors and how many parameters to estimate
%     case  'single'
%         sig_ylds.init      = zeros(mdsp.nts,1);
%         sig_ylds.init(:,1) = -1;
%         % The lower bounds of the estimated parameters
%         sig_ylds.lwBd      = -5*ones(mdsp.nts,1);
%         % The upper bounds of the estimated parameters
%         sig_ylds.upBd      = 5*ones(mdsp.nts,1);
%         % Elements of the parameter vector (matrix) different from zero.
%         sig_ylds.full      = ones(mdsp.nts,1);
%         % Elements of the parameter vector (matrix) estimated.
%         sig_ylds.est       = 0*ones(mdsp.nts,1);
%         % The distribution from which the priors are drawn.
%         sig_ylds.distr     = 4*ones(mdsp.nts,1);
%         % The first parameter of the prior distribution.
%         sig_ylds.alpha     = sig_ylds.init;
%         % sig_ylds.alpha(:,1)  =  sig_ylds.init(:,1);
%         % The Second parameter of the prior distribution.
%         sig_ylds.beta      = 1*ones(mdsp.nts,1);
%         % Transformation.
%         sig_ylds.trsf      = ones(mdsp.nts,1);
%     case  'full'
%         % The initial value of the parameters
%         sig_ylds.init  =  .01*eye(mdsp.nts);
%         % The lower bounds of the estimated parameters
%         sig_ylds.lwBd  =  .00001*eye(mdsp.nts);
%         % The upper bounds of the estimated parameters
%         sig_ylds.upBd  =  1000*eye(mdsp.nts);
%         % Elements of the parameter vector (matrix) different from zero.
%         sig_ylds.full  =   eye(mdsp.nts);
%         % Elements of the parameter vector (matrix) estimated.
%         sig_ylds.est   =   0*eye(mdsp.nts);
%         % The distribution from which the priors are drawn.
%         sig_ylds.distr =   3*eye(mdsp.nts);
%         % The first parameter of the prior distribution.
%         sig_ylds.alpha =  .1*eye(mdsp.nts);
%         % The Second parameter of the prior distribution.
%         sig_ylds.beta  =  .1*eye(mdsp.nts);
%         % Transformation.
%         sig_ylds.trsf  = zeros(mdsp.nts);    
%     otherwise
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Recast matrices and vectors
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[full.sig_p, est.sig_p, estBarsName{1}, full2est.sig_p, vec, dim.sig_p] = paramssubffrq(sig_p,[],[],[],[],[],[],[],[],{'sig_p_'});
dim.indSig_p    = dim.sig_p.full;
dim.indOptim{1} = dim.sig_p.est;
blockName{1}    = 'sig_p';

[full.phi_p, est.phi_p, estBarsName{2}, full2est.phi_p, vec, dim.phi_p] = paramssubffrq(phi_p,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'phi_p_'});
dim.indPhi_p    = dim.indSig_p  + dim.phi_p.full;
dim.indOptim{2} = dim.indOptim{1} + dim.phi_p.est;
blockName{2}    = 'phi_p';

[full.c_p, est.c_p, estBarsName{3}, full2est.c_p, vec, dim.c_p] = paramssubffrq(c_p,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'c_p_'});
dim.indC_p      = dim.indPhi_p + dim.c_p.full;
dim.indOptim{3} = dim.indOptim{2} + dim.c_p.est;
blockName{3}    = 'c_p';

[full.sig_q, est.sig_q, estBarsName{4}, full2est.sig_q, vec, dim.sig_q] = paramssubffrq(sig_q,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'sig_q_'});
dim.indSig_q    = dim.indC_p + dim.sig_q.full;
dim.indOptim{4} = dim.indOptim{ 3} + dim.sig_q.est ;
blockName{4}    = 'sig_q';

[full.phi_q, est.phi_q, estBarsName{5}, full2est.phi_q, vec, dim.phi_q] = paramssubffrq(phi_q,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'phi_q'});
dim.indPhi_q    = dim.indSig_q  + dim.phi_q.full;
dim.indOptim{5} = dim.indOptim{4} + dim.phi_q.est;
blockName{5}    = 'phi_q';

[full.c_q, est.c_q, estBarsName{6}, full2est.c_q, vec, dim.c_q] = paramssubffrq(c_q,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'c_q_'});
dim.indC_q      = dim.indPhi_q + dim.c_q.full;
dim.indOptim{6} = dim.indOptim{5} + dim.c_q.est;
blockName{6}    = 'c_q';

[full.rho_0, est.rho_0, estBarsName{7}, full2est.rho_0, vec, dim.rho_0] = paramssubffrq(rho_0,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'rho_0_'});
dim.indRho_0    = dim.indC_q + dim.rho_0.full;
dim.indOptim{7} = dim.indOptim{6} + dim.rho_0.est;
blockName{7}    = 'rho_0';

[full.rho_1, est.rho_1, estBarsName{8}, full2est.rho_1, vec, dim.rho_1] = paramssubffrq(rho_1,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'rho_1_'});
dim.indRho_1    = dim.indRho_0 + dim.rho_1.full;
dim.indOptim{8} = dim.indOptim{7} + dim.rho_1.est;
blockName{8}    = 'rho_1';

% [full.sig_ylds est.sig_ylds estBarsName{9} full2est.sig_ylds vec dim.sig_ylds] = paramssubf(sig_ylds,vec.full2est,vec.full,vec.est,vec.lwBd,vec.upBd,vec.fullName,vec.estName,vec.trsf,{'sig_ylds_'});
% dim.indSig_ylds = dim.indRho_1 + dim.sig_ylds.full;
% dim.indOptim{9} = dim.indOptim{8} + dim.sig_ylds.est;
% blockName{9}    = 'sig_ylds';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Determine which elements of the full parameter vector are actually
% estimated
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec.est2full = (1:numel(vec.full))';
if ~isempty(vec.full2est) 
    for j = 1:numel(vec.full2est)
        ind(j) = find(vec.est2full==vec.full2est(j)); 
    end
    vec.est2full(ind) = [];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

prms.dim  = dim;
prms.vec  = vec;
prms.full = full;
