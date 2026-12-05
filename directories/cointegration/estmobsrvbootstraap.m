function [out] = estmobsrvbootstraap(in)
nDraws = in.options.bootstrap.draws ;

% Step 1
% y1_t = a1 + b1 x1_t + e1_t
% x1_t+1 = mu1 + phi1 x1_t + eta1_t

% Step 2
% y2_t = a2 + b2 x12_t + e2_t    => a2 and b2 come from the term structure
% x2_t+1 = mu2 + phi2 x2_t + eta2_t

options         = in.options;
in.cointlongrun.xErr(:,options.mdl.stationary_rFactors_small_macro==0)=0;
step1XResidual  = in.cointlongrun.xErr; % eta_t
step1YResidual  = in.cointlongrun.yErr; % e_t
step2XResidual  = in.analysis.varAnalysis.lev{1, 1}.residuals_factors*in.options.mdl.ord';
step2YResidual  = in.analysis.yields_data.lev{1, 1}-in.analysis.yields_fit.lev{1, 1};
a1              = in.cointlongrun.prms.aMeas(:,:); % a
b1              = in.cointlongrun.prms.bMeas(:,:); % b
a1(options.mdl.stationary_rFactors_small_macro==0,:) = [];
b1(options.mdl.stationary_rFactors_small_macro==0,:) = [];
mu1             = in.cointlongrun.prms.mu; % a
phi1            = in.cointlongrun.prms.phi; % b

a2              = in.step2Joint.loadings.lev.a{1, 1};
b2              = in.step2Joint.loadings.lev.b{1, 1};
% a2              = in.coint.prms.aMeas(:,:); % a
% b2              = in.coint.prms.bMeas(:,:); % b
% a2(options.mdl.stationary_rFactors==0,:) = [];
% b2(options.mdl.stationary_rFactors==0,:) = [];
mu2             = in.coint.prms.mu; % a
phi2            = in.coint.prms.phi; % b
% theta_step1     = in.cointlongrun.xOpt; % optimal_theta step 1

x1_0            = in.cointlongrun.prms.x0';
draws = ceil((size(step1XResidual,1))*rand(nDraws,1));

x1              = zeros(size(step1XResidual,1)+options.mdl.nlunsp-1,size(phi1,1),nDraws);
y1              = NaN(size(step1YResidual,1)+options.mdl.nlunsp-1,size(b1,1),nDraws);
x1(1,:,:)       = repmat(x1_0,1,1,nDraws);
% x1(1,:,:)       = permute(in.cointlongrun.x(draws,:),[3 2 1]);

y1(1,:,:)       = repmat(a1,1,1,nDraws) + permute(b1 * permute(x1(1,:,:),[2 3 1]),[1 3 2]);

x2_PC           = zeros(size(step2XResidual,1)+options.mdl.nlunsp-1,options.mdl.nsrf_bestRating,nDraws);
x2              = zeros(size(step2XResidual,1)+options.mdl.nlunsp-1,size(phi2,1),nDraws);
y2              = NaN(size(step2YResidual,1)+options.mdl.nlunsp-1,size(b2,1),nDraws);
% x2_0            = in.coint.prms.x0';
x2(1,:,:)       = permute(in.coint.x(draws,:),[3 2 1]);

% x2_PC_0         = in.coint.prms.x0'*options.mdl.ord;
% x2_PC_0         = x2_PC_0(:,1:options.mdl.nsrf_bestRating);
x2_PC_0         =  in.coint.x(draws,:)*options.mdl.ord;
x2_PC_0         = x2_PC_0(:,1:options.mdl.nsrf_bestRating);
% x2(1,:,:)       = repmat(x2_0,1,1,nDraws);
% x2_PC(1,:,:)    = repmat(x2_PC_0,1,1,nDraws);

x2_PC(1,:,:)   = permute(x2_PC_0,[3 2 1]);
y2(1,:,:)       = repmat(a2,1,1,nDraws) + permute(b2 * permute(x2_PC(1,:,:),[2 3 1]),[1 3 2]);

blocks          = 1;
draws = ceil((size(step1XResidual,1)-blocks+1)*rand(nDraws,size(step1XResidual,1)+options.mdl.nlunsp-1));
blockDraws =  [];
for j = 1:blocks
    blockDraws =  cat(2, blockDraws, permute(draws,[2 3 1])+j-1);
end
blockDraws = permute(reshape(permute(blockDraws,[2 1 3]),[],1,size(blockDraws,3)),[1 3 2]);
for j = 2 : size(step1XResidual,1)+options.mdl.nlunsp-1
    x1(j,:,:) = (repmat(mu1,1,1,nDraws) + ...
        permute(phi1*permute(x1(j-1,:,:),[2 3 1]),[1 3 2]) +...
        permute(step1XResidual(permute(blockDraws(j,:),[2 1]),:),[2 3 1]));
    x2(j,:,:) = (repmat(mu2,1,1,nDraws) + ...
        permute(phi2*permute(x2(j-1,:,:),[2 3 1]),[1 3 2]) +...
        permute(step2XResidual(permute(blockDraws(j,:),[2 1]),:),[2 3 1]));
    jx2_PC         = permute(x2(j,:,:),[3 2 1])*options.mdl.ord;
    x2_PC(j,:,:)    = permute(jx2_PC(:,1:options.mdl.nsrf_bestRating,:),[3 2 1]);
%        y1(j,:,:) =  (repmat(a1,1,1,nDraws) + permute(b1 * permute(x1(j,:,:),[2 3 1]),[1 3 2])  +...
%           permute(step1YResidual(permute(blockDraws(j,:),[2 1]),:),[2 3 1])); %   repmat((a + b * x(j,:,:))',1,1,nDraws) + yErr;
    y1(j,:,:) =  (repmat(a1,1,1,nDraws) + permute(b1 * permute(x1(j,:,:),[2 3 1]),[1 3 2])); %   repmat((a + b * x(j,:,:))',1,1,nDraws) + yErr;
    %    y2(j,:,:) =  (repmat(a2,1,1,nDraws) + permute(b2 * permute(x2(j,:,:),[2 3 1]),[1 3 2])); %   repmat((a + b * x(j,:,:))',1,1,nDraws) + yErr;
    y2(j,:,:) =  (repmat(a2,1,1,nDraws) + permute(b2 * permute(x2_PC(j,:,:),[2 3 1]),[1 3 2])); %   repmat((a + b * x(j,:,:))',1,1,nDraws) + yErr;
    
end
options.mdl.xOpt1 = in.cointlongrun.xOpt; 
options.mdl.xOpt2 = in.coint.xOpt; 
clear in data
% in.cointlongrun.prms.bMeas(out.options.mdl.stationary_rFactors_small_macro==0,:) = [];

% load y
% get the errors for the bootstraap analysis
% Collect all variables present in the VAR(1). Spanned variables should
% come first (important for the choleski order, see function
% "indicatorsrotationsigma.m")

options.mdl.sa_first_vecm = options.mdl.sa_first_vecm/10;
options.mdl.fminsearch_first_vecm = options.mdl.fminsearch_first_vecm/10;
options.mdl.fminunc_first_vecm = options.mdl.fminunc_first_vecm/10;
options.mdl.sa_second_vecm = options.mdl.sa_second_vecm/10;
options.mdl.fminsearch_second_vecm = options.mdl.fminsearch_second_vecm/10;
options.mdl.fminunc_second_vecm = options.mdl.fminunc_second_vecm/10;
options.est.nLoops = 1;
options.est.nIterFmin = options.est.nIterFmin/20;
options.est.nIterSA = options.est.nIterSA/20;
% Use a general function to estimate VAR with OLS

y_coint_parallel_1 = y1(:,[1:3 5:6 4 7:8],:);
y_coint_parallel_2  = [x2_PC, x2(:,1:options.mdl.nstationaryurf,:)];
for jDraw = 1:nDraws
    optionsParallel{jDraw,1} = options;
end
% y2 = y2(options.mdl.nlunsp:end,:,:);

% y = [data.unsp(:,1+options.mdl.n_extra_macro:end-options.mdl.nst) data.inflexp data.inflexp_cf data.ratesexp_cf data.natural_rate];
% parpool('local',48)

parfor (jDraw = 1:nDraws) 
     
    disp(['Begin_step1_draw=',num2str(jDraw)]) 
    [outCointlongrun{jDraw,1}, outCoint{jDraw,1}] =  parcoint(y_coint_parallel_1(:,:,jDraw),y_coint_parallel_2(:,:,jDraw),options.mdl);
%     outCointlongrun{jDraw,1}    = cointegrationvarlongrun(y_coint_parallel_1(:,:,jDraw),options.mdl);
%     disp(['Begin_step2_draw=',num2str(jDraw)]) 
%     outCoint{jDraw,1}           = cointegrationvar(y_coint_parallel_2(:,:,jDraw),outCointlongrun{jDraw,1},options.mdl);
    disp(['End_step2_draw=',num2str(jDraw)]) 
%     outCointlongrun{jDraw,1}    = cointegrationvarlongrun(y_coint_parallel_1(:,:,jDraw),optionsParallel{jDraw,1}.mdl);
%     disp(['Begin_step2_draw=',num2str(jDraw)]) 
%     outCoint{jDraw,1}           = cointegrationvar(y_coint_parallel_2(:,:,jDraw),outCointlongrun{jDraw,1},optionsParallel{jDraw,1}.mdl);
%     disp(['End_step2_draw=',num2str(jDraw)]) 
%     outCointlongrun{jDraw,1}    = cointegrationvarlongrun(y_coint_parallel_1(:,:,jDraw),optionsParallel{jDraw,1}.mdl);
%     outCoint{jDraw,1}           = cointegrationvar(y_coint_parallel_2(:,:,jDraw),outCointlongrun{jDraw,1},optionsParallel{jDraw,1}.mdl);
end
 disp(['End_step_of_estimation']) 
% parfor (idx = 1:10, 0)
%   out(idx) = myFcn(idx);
% end
%     sp_unsp{jDraw,1}            = outCoint{jDraw,1}.x;
%     sp{jDraw,1}                 = sp_unsp{jDraw,1}(:,optionsParallel{jDraw,1}.mdl.spIndicator>0);
%     ylds{jDraw,1}               =  y2(:,:,jDraw);
%     optionsParallel{jDraw,1}.mdl.sig     =  outCoint{jDraw,1}.prms.sig;
%     optionsParallel{jDraw,1}.mdl.phi_p   =  outCoint{jDraw,1}.prms.phi;
%     optionsParallel{jDraw,1}.mdl.c_p     =  outCoint{jDraw,1}.prms.mu;
%     optionsParallel{jDraw,1}.mdl.indSig_q = indicatorsrotationsigma(optionsParallel{jDraw,1}.mdl.nsrf,optionsParallel{jDraw,1}.mdl.ord);
%     prms{jDraw,1}               = prmsspannedfactorsfrqcoint(optionsParallel{jDraw,1}.mdl);

 for j = 1:nDraws
     out_coint.(['out',num2str(j)])=outCoint{j, 1}; 

     out_cointLong.(['out',num2str(j)])=outCointlongrun{j, 1}; 


 end
 jj =1;
 for j = 1:nDraws
     try
         pi_hat(:,jj) = outCointlongrun{j, 1}.x(:,end-1);
         r_hat(:,jj) = outCointlongrun{j, 1}.x(:,end);
         jj =jj+1;
     end
     
 end
out.coint2 =     out_coint; 
 out.coint1 =     out_cointLong;
out.pi_hat = pi_hat;
out.r_hat = r_hat;
return
 for jDraw = 1:nDraws
     options.mdl.sig     =  outCoint{jDraw,1}.prms.sig;
     options.mdl.phi_p   =  outCoint{jDraw,1}.prms.phi;
     options.mdl.c_p     =  outCoint{jDraw,1}.prms.mu;
     options.mdl.indSig_q = indicatorsrotationsigma(options.mdl.nsrf,options.mdl.ord);
     
     prms{jDraw,1} = prmsspannedfactorsfrqcoint(options.mdl);
     
     %     prms{jDraw,1}  = outCointlongrun{jDraw,1}.parVec;
     
     %     % Take the elements of sig_p that correspond to sig_q
    prms{jDraw,1}.vec.indSig_q  = indicatorsrotationsigma(optionsParallel{jDraw,1}.mdl.nsrf,optionsParallel{jDraw,1}.mdl.ord);
    prms{jDraw,1}.lr_p          = outCoint{jDraw,1}.prms.mu_lr;
%     prms{jDraw,1}.vec.full      = prms.vec.full; 
    %
    %     % Pass the output of the general function to our setup
    %     out{jDraw,1}.cointlongrun         = outCointlongrun{jDraw,1};
    %     % Transfer the VAR parameters to the parameter vector
    [prms{jDraw,1}.vec.full, prms{jDraw,1}.vec.est] = var2prms(outCoint{jDraw,1}.prms.mu,...
        outCoint{jDraw,1}.prms.phi,...
        outCoint{jDraw,1}.prms.sig,...
        prms{jDraw,1},...
        optionsParallel{jDraw,1});
    x0{jDraw,1} = prms{jDraw,1}.vec.est;
    % Launch the maximum likelihood algorithms
    sp_unsp{jDraw,1}    = outCoint{jDraw,1}.x;
    sp{jDraw,1}         = sp_unsp{jDraw,1}(:,optionsParallel{jDraw,1}.mdl.spIndicator>0);
    ylds{jDraw,1}       =  y2(:,:,jDraw);
 end
 
parfor jDraw = 1:nDraws
    [estimates_vector_step2Joint{jDraw,1}, theta{jDraw,1}, llk{jDraw,1}] = optimix(sp_unsp{jDraw,1},sp{jDraw,1},ylds{jDraw,1},prms{jDraw,1},optionsParallel{jDraw,1},x0{jDraw,1});
end

for jDraw = 1:nDraws
    % Recast esimates into standard matrix presentations
    prms{jDraw,1}.vec.full(prms{jDraw,1}.vec.est2full)  = estimates_vector_step2Joint{jDraw,1};
    prms{jDraw,1}.vec.full                              = prmstransf(prms{jDraw,1}.vec.full,prms{jDraw,1}.vec.trsf,'trs2origin');
    step2Joint{jDraw,1}                                 = prms2mtrx(optionsParallel{jDraw,1}.mdl,prms{jDraw,1}.vec,prms{jDraw,1}.dim,prms{jDraw,1}.full);
end


%step2Joint{jDraw,1}
out.step2Joint.theta             = step2Joint; % keep params subject to ML search in vector form (for bootstrap)
out.step2Joint.llk               = llk; % keep global maximum value of objective function
% out.data                         = data ;
out.coint2 =     out_coint; 
out.coint1 =     out_cointLong; 
return
  