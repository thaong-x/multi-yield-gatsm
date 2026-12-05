% function [out, prms] = bootoilvar(data,options)
clear
load dataBootTest
addpath(genpath('directories'))
addpath(genpath('data')) 
bootIter = 500;
% Indicate specification of parameters related to the spanned
% factors. Among other things: initial values in (first) maximum
% likelihood algorithm, lower and upper bounds, and which
% parameters to estimate when considering the joint likelihood of
% the two systems of equations.
prms = prmsspannedfactorsfrq(options.mdl); 

% Take the elements of sig_p that correspond to sig_q
prms.vec.indSig_q = indicatorsrotationsigma(options.mdl.nsrf,options.mdl.ord);
 
% Step 1: Estimation of the VAR -----------------------------------
display(' ')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('STEP 1: ESTIMATION OF THE VAR')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display(' ESTIMATION OF THE A_tilde')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
% Use a general function to estimate VAR with OLS
% data.bh.second_sample = data.bh.second_sample(1:539,:);
% data.bh.time_second_sample = data.bh.time_second_sample(1:539,:);

BHErrors = bh([data.bh.first_sample], ...
    [data.bh.second_sample],options.mdl.nlunsp,0);    
blockSize = 3;       
out.data = data;  
out.BHErrors = BHErrors;
clear BHErrors
% for nboot = 1:bootIter
%     allIndicator1(:,nboot) = BlockBootstrap(3, (size(out.BHErrors.u1,1)));
%     allIndicator2(:,nboot) = BlockBootstrap(3, (size(out.BHErrors.u2,1)));
% end  
B = out.BHErrors.B;
u1 =  blockresiduals(out.BHErrors.u1,blockSize);
u2 =  blockresiduals(out.BHErrors.u2,blockSize);
allIndicator1 = ceil(size(u1,1)*rand(size(out.data.bh.time_first_sample,1),bootIter));
allIndicator2 = ceil(size(u2,1)*rand(size(out.data.bh.time_second_sample,1),bootIter));
parfor nboot = 1:bootIter

    X_first_sample = zeros(size(out.data.bh.time_first_sample,1),4);
    X_second_sample = zeros(size(out.data.bh.time_second_sample,1),4);
    indicator1 = allIndicator1(:,nboot) ;
    indicator2 = allIndicator2(:,nboot);
    e1 = reshape(reshape(u1(indicator1,:)',blockSize*4,[]),4,[])';
    e2 = reshape(reshape(u2(indicator2,:)',blockSize*4,[]),4,[])'; 
    e1 = e1(1:size(out.data.bh.time_first_sample,1),:); 
    e2 = e2(1:size(out.data.bh.time_second_sample,1),:);
     
    X_first_sample = [1*out.data.bh.first_sample(1:options.mdl.nlunsp,:); X_first_sample ];
    for j = 1:size(out.data.bh.time_first_sample,1)
        x = reshape(flip(X_first_sample(j:options.mdl.nlunsp+j-(1),:),1)',1,[]);
        X_first_sample(j+options.mdl.nlunsp,:) = (inv(out.BHErrors.A)*((B*[x 1]')'+1*e1(indicator1(j),:))')';
    end  

    X_second_sample(1:options.mdl.nlunsp,:) = X_first_sample(end-options.mdl.nlunsp+1:end,:);

    for j = options.mdl.nlunsp+1:size(out.data.bh.time_second_sample,1)
        x = reshape(flip(X_second_sample(j-options.mdl.nlunsp:j-1,:),1)',1,[]);
        X_second_sample(j,:) = (inv(out.BHErrors.A)*((B*[x 1]')'+1*e2(indicator2(j-options.mdl.nlunsp),:))')';
    end
    X_first_sample = X_first_sample(options.mdl.nlunsp+1:end,:); 
    bBoot{nboot} = bh([X_first_sample], ...
        [X_second_sample],options.mdl.nlunsp,1);
    nboot
end  

for j = 1:bootIter
    A_tilde(:,:,j) = bBoot{1,j}.A_tilde; 
    chi(j,1)  = bBoot{1, j}.chi; 
end 
 
alpha_qp  =  permute(A_tilde(1,3,:),[3 1 2]);
alpha_yp  =  permute(A_tilde(2,3,:),[3 1 2]);
beta_qy  =  permute(A_tilde(3,2,:),[3 1 2]);
beta_qp  =  permute(A_tilde(3,3,:),[3 1 2]);
xsi_inv  =  permute(A_tilde(3,4,:),[3 1 2]);
psi_1  =  permute(A_tilde(4,1,:),[3 1 2]);
psi_3  =  permute(A_tilde(4,3,:),[3 1 2]);
alpha_qp_quant =  quantile(-alpha_qp',[.167 .5 .84]);
alpha_yp_quant =  quantile(-alpha_yp',[.167 .5 .84]);
beta_qy_quant =  quantile(-beta_qy',[.167 .5 .84]);
beta_qp_quant =  quantile(-beta_qp',[.167 .5 .84]);
xsi_inv_quant =  quantile(-xsi_inv',[.167 .5 .84]);
psi_1_quant =  quantile(-psi_1',[.167 .5 .84]);
psi_3_quant =  quantile(-psi_3',[.167 .5 .84]);
% end
