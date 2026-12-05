function [jAnalysis] = parallel_ci(jBoot,jOptions)
c_p(:,:,j)    = jBoot.step2Joint.c_p;

phi_p(:,:,j)  = jBoot.step2Joint.phi_p;
sig_p(:,:,j)  = jBoot.step2Joint.sig_p;
sig_q(:,:,j)  = jBoot.step2Joint.sig_q;
c_q(:,:,j)    = jBoot.step2Joint.c_q;
phi_q(:,:,j)  = jBoot.step2Joint.phi_q;
rho_0(:,:,j)  = jBoot.step2Joint.rho_0;
rho_1(:,:,j)  = jBoot.step2Joint.rho_1;
% Re-defining "bootstrap" for outputconstruction if bootstrap was
% outputconstruction
[~, jAnalysis] = outputconstruction([jBoot.X(:,end-jOptions.mdl.nsrf+1:end) jBoot.X(:,1:end-jOptions.mdl.nsrf) ],jBoot.X(:,end-jOptions.mdl.nsrf+1:end) ,jBoot.Y,[],[],jBoot,jOptions);

end