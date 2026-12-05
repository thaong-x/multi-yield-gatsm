function out = parallelBootstraap(data,options,in,A,B,yErr,prms)
% prms_indp = prms;
% options_indp =options;
% clear
% clc

% load bootstraapdata
% Bootstrap risk factors and yield series --------------------------

X     = zeros(size(data.unsp,1),size(data.unsp,2)*options.mdl.nlunsp + size(data.local,2) + (size(data.sp,2))*options.mdl.nlsp); % the bootstrapped "Z" factors will be called "X"
X2     = zeros(size(data.unsp,1),size(data.unsp,2)*options.mdl.nlunsp + size(data.local,2) + (size(data.sp,2))*options.mdl.nlsp); % the bootstrapped "Z" factors will be called "X"
deltaUnspSp   = (size(data.unsp,1) - size(data.sp,1));
% X      = zeros(size(Z,1),size(Z,2)); % the bootstrapped "Z" factors will be called "X"
Y         = zeros(size(data.ylds,1),size(data.ylds,2));

jXOil     = in.VarOil.z(1,:); % as before Choleski ordering

X(1,1:size(data.unsp,2)*options.mdl.nlunsp) = jXOil; % give an initial value to oil factors and lags, as in Choleski ordering
Y(1,:) = data.ylds(1,:);  % give an initial value to yields

residuals =  zeros(size(data.unsp,1)-options.mdl.nlunsp, ... % number of rows is equal to total time period
    size(data.unsp,2)*options.mdl.nlunsp + size(data.local,2)+ size(data.sp,2)*options.mdl.nlsp); % number of columns is equal to total factors + lags
residuals(1:size(in.VarOil.errors,2),1:size(in.VarOil.errors,1)) = in.VarOil.errors';  % assign the right residuals/erros for oil factors
residuals(end - size(in.analysis.varAnalysis.lev{1, 1}.residuals_factors,1)+1 : end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2) +1:end) = ...
    in.analysis.varAnalysis.lev{1, 1}.residuals_factors(:,1:size(data.sp,2)*options.mdl.nlsp+ size(data.local,2)); % residuals_factors are ordered before choleski
i=1 ;
yy1 = zeros(size(data.yy1));
yy1(1,:) = data.yy1(1,:);
X2(1,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)) = reshape(data.yy1(1:options.mdl.nlunsp,:)',1,[]);

if options.bootstrap.user_block_size>0
    blocksize = options.bootstrap.user_block_size;
else
    blocksize = (4*.2*((size(data.unsp,1)-options.mdl.nlunsp))^(1/3));
end
indicator = BlockBootstrap(blocksize, (size(data.unsp,1)-options.mdl.nlunsp));
% indicator = BlockBootstrap(4*.2*((size(data.unsp,1)-options.mdl.nlunsp))^(1/3), (size(data.unsp,1)-options.mdl.nlunsp));
% indicator2 = BlockBootstrap(4*.2*((size(data.unsp,1)-options.mdl.nlunsp))^(1/3), (size(data.unsp,1)-options.mdl.nlunsp));

while i < deltaUnspSp+1
    wild_multiplicator = options.bootstrap.wild*normrnd(0,1)+1-options.bootstrap.wild;
    %     indicator = ceil((size(data.unsp,1)-options.mdl.nlunsp)*(rand+.0000000000000001)); % "+0.000...01" to avoid indicator to be rounded to 0
    %     X(i+1,1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2))    = ...
    %         in.step2Joint.phi_p(1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2),1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))...
    %         * X(i,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))'  + in.step2Joint.c_p(1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2),1) ...
    %         + normrnd(0,1)*residuals(indicator,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))'; % ordered as in Choleski ordering
    jXRes = residuals(indicator(i),1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))';
    if length(indicator(i))>1
        jXRes = jXRes - mean(jXRes); 
    end
    
    X(i+1,1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2))    = ...
        in.step2Joint.phi_p(1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2),1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))...
        * X(i,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))'  + in.step2Joint.c_p(1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2),1) ...
        + wild_multiplicator*jXRes; % ordered as in Choleski ordering
    %
    %     if i > deltaUnspSp+1 - (options.mdl.nlunsp)
    %         X(i+1,1:size(data.unsp,2))    = data.unsp(i+1,size(data.local,2)+1:end);
    %     end
    if i < size(data.yy1,1)+1
        %     wild_multiplicator      = normrnd(0,1);
        indicator_ii = ceil((size(data.unsp,1)-options.mdl.nlunsp)*(rand+.0000000000000001)); % "+0.000...01" to avoid indicator to be rounded to 0
        X2(i+1,1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2))    = ...
            in.step2Joint.phi_p(1:end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2),1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))...
            * X2(i,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))'  + in.step2Joint.c_p(1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2),1) ...
            + normrnd(0,1)*residuals(indicator_ii,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2))'; % ordered as in Choleski ordering
        yy1(i+1,:) = X2(i+1,1:size(data.yy1,2));
    end
    i = i+1;
end
% observMdl           = varm(size(data.sp,2),1);
% observEst           = estimate(observMdl,data.sp);
% observError         = data.sp(2:end,:)-(observEst.Constant+observEst.AR{1,1} * data.sp(1:end-1,:)')';
% Phi                 = observEst.AR{1,1};
% cObs                = observEst.Constant;

% X(i,1:end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)) = in.data.unsp(1,size(data.local,2)+1:end);
if isempty(data.local)
    X(i,end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2)+1:end) = [data.sp(1,:)];
else
    X(i,end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2)+1:end) = [data.local(1,:) data.sp(1,:)];
end
% X_indp       = X;
% Y_indp       = Y;
% jX_indp_prev      = data.sp(1,:);
% observError = [0*observError(1,:);observError];

if options.bootstrap.user_block_size>0
    blocksize = options.bootstrap.user_block_size;
else
    blocksize = 4*.2*(size(yErr,1))^(1/3);
end

indicator = BlockBootstrap(blocksize, size(yErr,1));

ii =1;
while i < size(data.unsp,1)
    %     indicator               = ceil(size(yErr,1)*(rand+.0000000000000001)); % "+0.000...01" to avoid indicator to be rounded to 0
    wild_multiplicator = options.bootstrap.wild*normrnd(0,1)+1-options.bootstrap.wild;
    
    jXRes = residuals(indicator(ii)+deltaUnspSp-options.mdl.nlunsp,:)';
    jYRes = yErr(indicator(ii),:)';
    if length(indicator(ii))>1
        jXRes = jXRes - mean(jXRes);
        jYRes = jYRes - mean(jYRes);
    end
    %     X(i+1,:)                = (in.step2Joint.c_p+in.step2Joint.phi_p*X(i,:)'+wild_multiplicator*residuals(indicator+deltaUnspSp-options.mdl.nlunsp,:)')'; % ordered as in Choleski ordering
    X(i+1,:)                = (in.step2Joint.c_p+in.step2Joint.phi_p*X(i,:)'+wild_multiplicator*jXRes)'; % ordered as in Choleski ordering
    jX                      = X(i+1,:)*options.mdl.ord; % as before Choleski ordering
    %     jX_indp_prev  = (cObs + Phi*jX_indp_prev'+ wild_multiplicator*observError(indicator(ii),:)')';
    %     Y(i-deltaUnspSp+1,:)    = (A + B*jX(1:options.mdl.nsrf)'+yErr(indicator,:)')';
    %     Y_indp(i-deltaUnspSp+1,:)    = (A + B*jX_indp_prev'+yErr(indicator,:)')';
    Y(i-deltaUnspSp+1,:)    = (A + B*jX(1:options.mdl.nsrf)'+jYRes)';
    %     Y_indp(i-deltaUnspSp+1,:)    = (A + B*jX_indp_prev'+yErr(indicator(ii),:)')';
    %     X_indp(i+1,:)                = X(i+1,:);
    %     X_indp(i+1,end-size(data.sp,2)*options.mdl.nlsp - size(data.local,2)+1:end)        = jX_indp_prev;
    i                           = i+1;
    ii                          = ii+1;
end

BH = bhBoot(yy1,X(:,1:size(data.unsp,2)),options.mdl.nlunsp,in.BH.theta_max);
jVar.outVarUnps = varestimate(X(:,1:size(data.unsp,2)),options.mdl.nlunsp,options.mdl.penalty_complex_eigenvalues,options.mdl,options.est);
jVar.outVarUnps.sigma = inv(BH.A_tilde)*diag(std((BH.A_tilde*jVar.outVarUnps.errors)'));
BH.d = diag(std((BH.A*jVar.outVarUnps.errors)'));
BH.sigmae = sqrt(BH.theta_max(8)*var(jVar.outVarUnps.errors(:,3))*BH.theta_max(5));



outVarUnps = varestimate(data.unsp,options.mdl.nlunsp,options.mdl.penalty_complex_eigenvalues,options.mdl,options.est);
jVar.outVarUnps.b = BH.B(:,[end 1:end-1]);
BH.err = BH.err(end-size(outVarUnps.errors,2)+1:end,:);
for j=1:size(BH.err,2)
    BH.d(j,j) = std(BH.err(:,j));
    BH.err(:,j) = BH.err(:,j)/std(BH.err(:,j));
end
jVar.outVarUnps.sigma = inv(BH.A)*BH.d;
jVar.outVarUnps.errors = outVarUnps.sigma * BH.err';
%         BH.d = diag(std((BH.A*outVarUnps.errors)'));
BH.sigmae = sqrt(BH.theta_max(8)*var(jVar.outVarUnps.errors(:,3))*BH.theta_max(5));
BH.sigmautilde = std((BH.A_tilde*jVar.outVarUnps.errors)')';
BH.sigmau = std((BH.A_tilde*jVar.outVarUnps.errors)')';
BH.sigmau(3) = sqrt(BH.sigmau(3).^2 -  (BH.sigmae*inv(BH.theta_max(5))).^2);
BH.sigmau(4) = sqrt(BH.sigmau(4).^2 -  BH.sigmae.^2)*inv(BH.theta_max(5));

options.est.bOpt = in.VarTSF.b;
options.est.sigmaOpt = in.VarTSF.sigma;

if   options.mdl.lagimpact
    jVar.outVar = varestimateexog_priors(X(deltaUnspSp+1:end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)+1:end),1,[jVar.outVarUnps.z(end-size(data.sp,1)+2:end,:) (BH.err(end-size(data.sp,1)+2:end,:))],options.est);
    %     jVar.outVar = varestimateexog(X(deltaUnspSp+1:end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)+1:end),1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jVar.outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(jVar.outVarUnps.sigma)*jVar.outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
    %     jVar_indp.outVar = varestimateexog(X_indp(deltaUnspSp+1:end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)+1:end),1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jVar.outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(jVar.outVarUnps.sigma)*jVar.outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
else
    jVar.outVar = varestimateexog(X(deltaUnspSp+1:end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)+1:end),1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jVar.outVarUnps.z(end-size(data.sp,1)+2:end,1:options.mdl.nurf) (inv(jVar.outVarUnps.sigma)*jVar.outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
    %     jVar_indp.outVar = varestimateexog(X_indp(deltaUnspSp+1:end,end-size(data.sp,2)*options.mdl.nlsp- size(data.local,2)+1:end),1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jVar.outVarUnps.z(end-size(data.sp,1)+2:end,1:options.mdl.nurf) (inv(jVar.outVarUnps.sigma)*jVar.outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
end


% Pass the output of the general function to our setup
step1VAR.c_p         = [jVar.outVarUnps.b(:,1); zeros((options.mdl.nlunsp -1)*(options.mdl.nurf-options.mdl.nlocalunsp),1);  jVar.outVar.b(:,1)];
% step1VAR_indp.c_p         = [jVar.outVarUnps.b(:,1); zeros((options.mdl.nlunsp -1)*(options.mdl.nurf-options.mdl.nlocalunsp),1);  jVar_indp.outVar.b(:,1)];
if   options.mdl.lagimpact
    step1VAR.phi_p       = [jVar.outVarUnps.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
        eye((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1)) zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
        jVar.outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) jVar.outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
    %     step1VAR_indp.phi_p       = [jVar.outVarUnps.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
    %         eye((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1)) zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
    %         jVar_indp.outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) jVar_indp.outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
else
    step1VAR.phi_p       = [jVar.outVarUnps.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
        eye(options.mdl.nurf*(options.mdl.nlunsp-1)) zeros(options.mdl.nurf*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
        jVar.outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) zeros(options.mdl.nsrf,options.mdl.nurf*(options.mdl.nlunsp-1))  jVar.outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
    %     step1VAR_indp.phi_p       = [jVar.outVarUnps.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
    %         eye(options.mdl.nurf*(options.mdl.nlunsp-1)) zeros(options.mdl.nurf*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
    %         jVar_indp.outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) zeros(options.mdl.nsrf,options.mdl.nurf*(options.mdl.nlunsp-1))  jVar_indp.outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
end

step1VAR.sig_p       = [jVar.outVarUnps.sigma zeros(options.mdl.nurf-options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)+options.mdl.nsrf+options.mdl.nlocalunsp);
    zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1),(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp)+options.mdl.nsrf+options.mdl.nlocalunsp)
    jVar.outVar.b(:,end-(options.mdl.nurf-options.mdl.nlocalunsp)+1:end) zeros(options.mdl.nsrf+options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)) jVar.outVar.sigma];

% step1VAR_indp.sig_p       = [jVar.outVarUnps.sigma zeros(options.mdl.nurf-options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)+options.mdl.nsrf+options.mdl.nlocalunsp);
%     zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1),(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp)+options.mdl.nsrf+options.mdl.nlocalunsp)
%     jVar_indp.outVar.b(:,end-(options.mdl.nurf-options.mdl.nlocalunsp)+1:end) zeros(options.mdl.nsrf+options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)) jVar_indp.outVar.sigma];

clear jVar BH

% Store VAR parameters --------------------------------------------
out.Y    = Y;
out.X    = X(deltaUnspSp + 1:end,:);
% out.Y_indp    = Y_indp;
% out.X_indp    = X_indp(deltaUnspSp + 1:end,:);

Z        = out.X*options.mdl.ord;
% Z_indp        = out.X_indp*options.mdl.ord;
% out.BH = BH;
clear X Y
% Transfer the VAR parameters to the parameter vector
[prms.vec.full, prms.vec.est] = var2prms(step1VAR.c_p(:,:),step1VAR.phi_p(:,:),step1VAR.sig_p(:,:),prms,options);
% [prms_indp.vec.full, prms_indp.vec.est] = var2prms(step1VAR_indp.c_p(:,:),step1VAR_indp.phi_p(:,:),step1VAR_indp.sig_p(:,:),prms,options);
clear step1VAR
% Use ML estimates to restart search algorithms after each bootstrap
% iteration
%         prms.vec.est = in.step2Joint.theta; % IMPORTANT (to save time in ML search for each bootstrap iteration)
x0 = prms.vec.est; % set initial values of ML search after bootstrap as ML estimates
% x0_indp = prms_indp.vec.est; % set initial values of ML search after bootstrap as ML estimates

% Joint maximum likelihood estimation -----------------------------

[~, estimates_vector_step2Joint, llk] = evalc('optimix(out.X, Z(:,1:size(data.sp,2)),out.Y,prms,options,x0)'); % "evalc()" to turn off anything printed in the MATLAB prompt
% [~, estimates_vector_step2Joint_indp, llk_indp] = evalc('optimix(out.X_indp, Z_indp(:,1:size(data.sp,2)),out.Y_indp,prms_indp,options,x0_indp)'); % "evalc()" to turn off anything printed in the MATLAB prompt

% Recast estimates into standard matrix presentations and storing
prms.vec.full(prms.vec.est2full) = estimates_vector_step2Joint;
prms.vec.full                    = prmstransf(prms.vec.full,prms.vec.trsf,'trs2origin');
out.step2Joint                   = prms2mtrx(options.mdl,prms.vec,prms.dim,prms.full);
% prms_indp.vec.full(prms_indp.vec.est2full) = estimates_vector_step2Joint_indp;
% prms_indp.vec.full               = prmstransf(prms_indp.vec.full,prms.vec.trsf,'trs2origin');
% out.step2Joint_indp              = prms2mtrx(options_indp.mdl,prms_indp.vec,prms_indp.dim,prms_indp.full);

