function [out, prms] = estmobsrvboot(data,options,bootData)
data.bh.first_sample = bootData.first_sample;
data.bh.second_sample = bootData.second_sample;
data.sp = bootData.sp;
data.ylds = bootData.ylds;
prms = prmsspannedfactorsfrq(options.mdl);
prms.vec.indSig_q = indicatorsrotationsigma(options.mdl.nsrf,options.mdl.ord);

BH = bh(data.bh.first_sample, data.bh.second_sample,options);

VarOil.b = inv(BH.A)*BH.B(:,[end 1:end-1]);
VarOil.z = BH.xxx2(:,1:end-1);
for j=1:size(BH.u2,2)
    BH.d(j,j) = std(BH.u2(:,j));
    BH.u2sdt(:,j) = BH.u2(:,j)/std(BH.u2(:,j));
end
VarOil.sigma = inv(BH.A)*BH.d;
%         outVarUnps.errors = outVarUnps.sigma * BH.err';
VarOil.errorsStd= BH.u2sdt;
VarOil.errors = inv(BH.A)*BH.u2sdt'; % BH errors are multiplied by the standard deviations

options.est.lags = options.mdl.nlunsp;
options.est.nsrf = options.mdl.nsrf;
options.est.nurf = options.mdl.nurf;
if   options.mdl.lagimpact
    %             outVar = varestimateexog([data.local data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(outVarUnps.sigma)*outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
    outVar = varestimateexog_priors([data.local data.sp],1,[VarOil.z(end-size(data.sp,1)+2:end,:) BH.u2sdt(end-size(data.sp,1)+2:end,:)],options.est);
    %             outVar1 = varestimateexog_priors_old([data.local data.sp],1,[outVarUnps.z(end-size(data.sp,1)+2:end,:) BH.err(end-size(data.sp,1)+2:end,:)],options.est);

    %                     jlocal = lagmatrix1(data.local(1:end,:),options.mdl.nlunsp);
    %             jlocal = jlocal(:,2:end);
    %             outVar = varestimateexog([data.local(end-size(data.sp,1)+1:end,:) data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jlocal(end-size(data.sp,1)+2:end,1:end-options.mdl.nlocalunsp) outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(outVarUnps.sigma)*outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);

else
    outVar = varestimateexog([data.local data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[VarOil.z(end-size(data.sp,1)+2:end,1:options.mdl.nurf) VarOil.errorsStd(:,end-size(data.sp,1)+2:end)],options.est);
end
%          [outVar.b, outVar.sigma] = penalizedVARlnlik(outVar.y',outVar.z,outVar.b,outVar.sigma);
out.BH = BH;
out.VarOil = VarOil;
out.VarTSF = outVar;
%         cointegrationvarlongrun(data.sp,[outVarUnps.z(end-size(data.sp,1)+2:end,:) BH.err(end-size(data.sp,1)+2:end,:)],options)
% Pass the output of the general function to our setup
out.step1VAR.c_p         = [VarOil.b(:,1); zeros((options.mdl.nlunsp -1)*(options.mdl.nurf-options.mdl.nlocalunsp),1);  outVar.b(:,1)];
if   options.mdl.lagimpact
    out.step1VAR.phi_p       = [VarOil.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
        eye((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1)) zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
        outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
else
    out.step1VAR.phi_p       = [VarOil.b(:,2:end) zeros(options.mdl.nurf,options.mdl.nsrf);...
        eye(options.mdl.nurf*(options.mdl.nlunsp-1)) zeros(options.mdl.nurf*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
        outVar.b(:,options.mdl.nsrf+2:1+options.mdl.nsrf+options.mdl.nurf) zeros(options.mdl.nsrf,options.mdl.nurf*(options.mdl.nlunsp-1))  outVar.b(:,2:options.mdl.nsrf+1)];
end
out.step1VAR.sig_p       = [VarOil.sigma zeros(options.mdl.nurf-options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)+options.mdl.nsrf+options.mdl.nlocalunsp);
    zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1),(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp)+options.mdl.nsrf+options.mdl.nlocalunsp)
    outVar.b(:,end-(options.mdl.nurf-options.mdl.nlocalunsp)+1:end) zeros(options.mdl.nsrf+options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)) outVar.sigma];
out.step1VAR.stdErrC_p   = outVar.stErrors(:,1);
out.step1VAR.stdErrPhi_p = outVar.stErrors(:,2:end);
%         out.step1VAR.tStatsPhi_p = out.step1VAR.phi_p./out.step1VAR.stdErrPhi_p;

% Transfer the VAR parameters to the parameter vector

[prms.vec.full, prms.vec.est] = var2prms(out.step1VAR.c_p,out.step1VAR.phi_p,out.step1VAR.sig_p,prms,options);
data.unsp = lagmatrix1(data.bh.second_sample,options.mdl.nlunsp);
data.unsp = data.unsp(:,2:end);

data.unsp   = data.unsp(end-size(data.sp,1)+1:end,:);
data.unsp = [data.bh.second_sample(end-size(data.sp,1)+1:end,:) data.unsp(:,1:end-size(data.bh.second_sample,2))];

data.unsp   =[data.local, data.unsp];
data_sp_unsp = [data.sp, data.unsp];
out.step1VAR.eigenvalues_phi_p         = eig(out.step1VAR.phi_p);
out.step1VAR.eigenvalues_phi_p_modulus = abs(out.step1VAR.eigenvalues_phi_p);

 
% Specify a starting point for the first algorithm in function "optimix.m"
x0 = prms.vec.est;   

% Launch the maximum likelihood algorithms
[estimates_vector_step2Joint, theta, llk] = optimix(data_sp_unsp*options.mdl.ord',data.sp,data.ylds,prms,options,x0);

% Recast estimates into standard matrix presentations
prms.vec.full(prms.vec.est2full) = estimates_vector_step2Joint;
prms.vec.full(prms.vec.est2full) = theta;
prms.vec.full                    = prmstransf(prms.vec.full,prms.vec.trsf,'trs2origin');
prms.vec.est                     = theta;
out.step2Joint                   = prms2mtrx(options.mdl,prms.vec,prms.dim,prms.full);
out.step2Joint.theta             = theta; % keep params subject to ML search in vector form (for bootstrap)
out.step2Joint.llk               = llk; % keep globout.step2Joint.rho_1al maximum value of objective function
out.data                         = data ;
out.dataName                     = options.nm.rf; 
end
