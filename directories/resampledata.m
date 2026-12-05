function [out] = resampledata(in)
% clear 
% clc 
% close all
% addpath(genpath('directories')) 
% addpath(genpath('data')) 
% load bootTest 
bootIter = in.options.bootstrap.draws ; 
% BHErrors = bh([data.bh.first_sample], ...
%     [data.bh.second_sample],options.mdl.nlunsp,0);    
blockSize = in.options.bootstrap.user_block_size;        
% out.BHErrors = BHErrors;
% clear BHErrors
% for nboot = 1:bootIter
%     allIndicator1(:,nboot) = BlockBootstrap(3, (size(out.BHErrors.u1,1)));
%     allIndicator2(:,nboot) = BlockBootstrap(3, (size(out.BHErrors.u2,1)));
% end  
% nsrf    = in.options.mdl.nsrf; 
B       = in.BH.B; 
invA    = inv(in.BH.A); 
c_p     = in.step2Joint.c_p(end-in.options.mdl.nsrf+1:end,:); 
phi_p   = in.step2Joint.phi_p(end-in.options.mdl.nsrf+1:end,:); 
sp      = in.data.sp; 
xOil    = in.data.bh.second_sample(end-size(sp)+1-in.options.mdl.nlunsp:end,:); 
a = 0*in.step2Joint.loadings.a; 
% b = 0*in.step2Joint.loadings.b; 
b = in.options.mdl.w'; 

reg1 = regstats(sp(2:end,1),sp(1:end-1,:)); 
reg2 = regstats(sp(2:end,2),sp(1:end-1,:));
reg3 = regstats(sp(2:end,3),sp(1:end-1,:));
b_sp = [reg1.beta'
reg2.beta'
reg3.beta']; 
u4 = [reg1.r reg2.r reg3.r]; 
% u4 = zeros(size(sp,1),in.options.mdl.nsrf); 
u5 = in.analysis.yields_data - in.analysis.yields_fit; 
% for j = 2: size(sp,1)
%     jOil    =    reshape(flip(xOil(j-1:in.options.mdl.nlunsp+j-2,:),1)',1,[]);
%     u4(j,:) = sp(j,:) - (c_p' + (phi_p*[jOil sp(j-1,:)]')'); 
% end 
% u4      =   u4(2:end,:);  
u1      =   blockresiduals(in.BH.u1,blockSize);
u2      =   blockresiduals(in.BH.u2(1:end-size(u4,1),:),blockSize);
u3      =   blockresiduals(in.BH.u2(end-size(u4,1)+1:end,:),blockSize);
u4      =   blockresiduals(u4,blockSize);
u5      =   blockresiduals(u5,blockSize);
% u3      = 
% allIndicator1 = ceil(size(u1,1)*rand(size(in.data.bh.time_first_sample,1),bootIter));
% allIndicator2 = ceil(size(u2,1)*rand(size(u2,1)+in.options.mdl.nlunsp,bootIter));
% allIndicator3 = ceil(size(u3,1)*rand(size(sp,1),bootIter));
for nboot = 1:bootIter
    % condition = 1;
    % while condition
        X_first_sample = zeros(size(in.data.bh.time_first_sample,1),4);
        X_second_sample = zeros(size(in.data.bh.time_second_sample,1),4);
        X_sp        = zeros(size(sp,1),size(sp,2));
        Y           =  0* in.analysis.yields_data;
        X_sp(1,:)   = sp(1,:);
        Y(1,:)      = in.analysis.yields_data(1,:);
        indicator1 = ceil(size(u1,1)*rand(size(in.data.bh.time_first_sample,1),1));
        indicator2 = ceil(size(u2,1)*rand(size(u2,1)+in.options.mdl.nlunsp,1));
        indicator3 = ceil(size(u3,1)*rand(size(sp,1),1));
        % indicator1 = allIndicator1(:,nboot) ;
        % indicator2 = allIndicator2(:,nboot);
        % indicator3 = allIndicator3(:,nboot);
        e1 = reshape(reshape(u1(indicator1,:)',blockSize*4,[]),4,[])';
        e2 = reshape(reshape(u2(indicator2,:)',blockSize*4,[]),4,[])';
        e3 = reshape(reshape(u3(indicator3,:)',blockSize*4,[]),4,[])';
        e4 = reshape(reshape(u4(indicator3,:)',blockSize*3,[]),3,[])';
        e5 = reshape(reshape(u5(indicator3,:)',blockSize*10,[]),10,[])';
        e1 = e1(1:size(in.data.bh.time_first_sample,1),:);
        e2 = e2(1:size(in.data.bh.time_second_sample,1)-size(sp,1),:);
        e3 = e3(1:size(sp,1),:);
        e4 = e4(1:size(sp,1),:);
        e5 = e5(1:size(sp,1),:);
        X_first_sample = [1*in.data.bh.first_sample(1:in.options.mdl.nlunsp,:); X_first_sample ];
        for j = 1:size(in.data.bh.time_first_sample,1)
            x = reshape(flip(X_first_sample(j:in.options.mdl.nlunsp+j-1,:),1)',1,[]);
            X_first_sample(j+in.options.mdl.nlunsp,:) = (invA*((B*[x 1]')'+1*e1(indicator1(j),:))')';
        end

        X_second_sample(1:in.options.mdl.nlunsp,:) = X_first_sample(end-in.options.mdl.nlunsp+1:end,:);

        % for j = options.mdl.nlunsp+1:size(data.bh.time_second_sample,1)
        %     x = reshape(flip(X_second_sample(j-options.mdl.nlunsp:j-1,:),1)',1,[]);
        %     X_second_sample(j,:) = (invA*((B*[x 1]')'+1*e2(indicator2(j-options.mdl.nlunsp),:))')';
        % end
        jj = in.options.mdl.nlunsp+1;
        for j = in.options.mdl.nlunsp+1:size(in.data.bh.time_second_sample,1)-size(sp,1)
            x = reshape(flip(X_second_sample(j-in.options.mdl.nlunsp:j-1,:),1)',1,[]);
            X_second_sample(j,:) = (invA*((B*[x 1]')'+1*e2(indicator2(j-in.options.mdl.nlunsp),:))')';
            jj = jj + 1;
        end
        % make sure to start the bootstraaped data form the same initial
        % point 
        X_second_sample(jj-(in.options.mdl.nlunsp)+1:jj,:) = in.data.bh.second_sample(jj-(in.options.mdl.nlunsp)+1:jj,:); 
        jj = jj + 1;
        for j = 2:size(sp,1)
            x           = reshape(flip(X_second_sample(jj-in.options.mdl.nlunsp:jj-1,:),1)',1,[]);
            % X_sp(j,:)   = c_p' + (phi_p*[x X_sp(j-1,:)]')' + e4(indicator3(j,:),:);
            X_sp(j,:)   = b_sp(:,1)' + (b_sp(:,2:end)*[X_sp(j-1,:)]')' + e4(indicator3(j,:),:);
            Y(j,:)      = a' + (b*X_sp(j,:)')' + 1*e5(indicator3(j,:),:);
            X_second_sample(jj,:) = (invA*((B*[x 1]')'+1*e3(indicator3(j,:),:))')';
            jj = jj + 1;
        end
        X_first_sample              = X_first_sample(in.options.mdl.nlunsp+1:end,:);
        out{nboot}.first_sample     = X_first_sample;
        out{nboot}.second_sample    = X_second_sample;
        out{nboot}.sp               = X_sp;
        out{nboot}.ylds             = Y;
        % condition = min(min(Y))<-2; 
    % end 
end

