function OUT = myvecmestimate(y,y_lags,l,d,zero_restrictions, intercept,block_order)
% clear 
% clc
% load   varData

% y = cumsum(randn(1000,10)); 
% l = 3; 
% d = 2;
% zero_restrictions = 1; 
% intercept = 0;
% GOAL: VAR Estimation, references Shummway and Stoffer pag 302 (note that
%       in this code y=y' and z=z)
% INPUT:
%   y =   economic data
%   l1 =   number of lags first block
%   l2 =   number of lags second block

% OUTPUT:
%   OUT.error           =  Errors in the VAR estimaion
%   OUT.b               =  Var estimation of the coefficients
%   OUT.standardErros   =  Standard errors of coefficients
%   OUT.variance  =  Variance covariance matrix of the error terms
%   OUT.sigma           =  Choleski decomposition of the Variance
%   Covariance matrix.
% SHORT DESCRIPTION:
%   Transform the inputs in the form:
%               y   =  Beta*z,
%   Where:
%              y    =  Matrix of depentent variables
%              z    =  Matrix of  lagvariables puls the constant
%              Beta =  Matrix of coefficients
% AUTHORS: Hans Dewachter and Leonardo Iania
intercept =1;
[N,T]   =   size(y);  
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y

if zero_restrictions
    z = [y_lags]'; 
    if intercept==0
        z = z(2:end,:);
    end
    z_unrestr = z';
    z_unrestr = z_unrestr(1:end-1,:);
    OUT.y0_unrestr  = y(1:end-d,1);
    OUT.yMean_unrestr  = mean(y(1:end-d,:),2);
    OUT.y_unrestr   =   y(1:end-d,(l+1:end));
    BB = []; 
    for ll = 1:size(OUT.y_unrestr,1) 
        [B,FitInfo]  = lasso(z_unrestr,OUT.y_unrestr(ll,:),'Alpha',.5,'CV',10);
        [B1,FitInfo1]  = lasso(z_unrestr,OUT.y_unrestr(ll,:),'Alpha',.5);
        sumMse = .25*sqrt(FitInfo.MSE)+.75*sqrt(FitInfo1.MSE); 
        BB = [BB; FitInfo.Intercept((sumMse == min(sumMse))>0) B(2:end,(sumMse == min(sumMse))>0)']; 
    end 
        OUT.b_unrestr   =  BB;% Estimate coefficients

%     OUT.b_unrestr   =   OUT.y_unrestr * z_unrestr * inv(z_unrestr'*z_unrestr);% Estimate coefficients
    OUT.varianceSum_unrestr   =   zeros(N-d);% Preallocate variance
    for j=1:(T-l),% Estimate variance and errors
        OUT.errors_unrestr(:,j)=OUT.y_unrestr(:,j)-OUT.b_unrestr*z_unrestr(j,:)';
        OUT.varianceSum_unrestr   =   OUT.varianceSum_unrestr + OUT.errors_unrestr(:,j) * OUT.errors_unrestr(:,j)';
    end
    OUT.variance_unrestr  =   ((T-l)^(-1)) * OUT.varianceSum_unrestr; 
    zzsum_unrestr           =   0*z_unrestr(1,:)' * z_unrestr(1,:);
    for j=1:(T-l),% Estimate Standard Errors
        zzsum_unrestr   =   zzsum_unrestr + z_unrestr(j,:)' * z_unrestr(j,:);
    end
    [e, OUT.sigma_unrestr] = checkcov(OUT.variance_unrestr,'sqrt');
    OUT.stErrors_unrestr       =    sqrt(diag(OUT.variance_unrestr)*diag(inv(zzsum_unrestr))');
    if intercept==0
        OUT.stErrors_unrestr = cat(2, 0*OUT.stErrors_unrestr(:,1), OUT.stErrors_unrestr);
        OUT.b_unrestr = [0*OUT.b_unrestr(:,1) OUT.b_unrestr];
    end 
    z_restricted = [z; y(end-(d)+1:end,l:end)]';
    z_restricted = [z_restricted(1:end-1,:) (inv(OUT.sigma_unrestr)*OUT.errors_unrestr)'];
    
%     z_restricted  =  [ones(size(z_restricted,1),1) z_restricted];
%     if intercept==0
%         z_restricted = z_restricted(:,2:end);
%     end
    OUT.y0_restricted  = y(end-d+1:end,l);
    OUT.yMean_restricted  = mean(y(end-d+1:end,:),2); 
    OUT.y_restricted   =   y(end-d+1:end,(l+1:end)); 
        BB = [];
    for ll = 1: size(OUT.y_restricted,1)
        [B,FitInfo]  = lasso(z_restricted,OUT.y_restricted(ll,:),'Alpha',0.5,'CV',10);
        [B1,FitInfo1]  = lasso(z_restricted,OUT.y_restricted(ll,:),'Alpha',0.5);
        sumMse = .25*sqrt(FitInfo.MSE)+.75*sqrt(FitInfo1.MSE); 
        BB = [BB; FitInfo.Intercept((sumMse == min(sumMse))>0) B(2:end,(sumMse == min(sumMse))>0)']; 
    end   
    OUT.b_restricted   =  BB;% Estimate coefficients
%     OUT.b_restricted   =   OUT.y_restricted * z_restricted * inv(z_restricted'*z_restricted);% Estimate coefficients
    OUT.varianceSum_restricted    =   zeros(d);% Preallocate variance
    for j=1:(T-l),% Estimate variance and errors
        OUT.errors_restricted(:,j)=OUT.y_restricted(:,j)-OUT.b_restricted*z_restricted(j,:)';
        OUT.varianceSum_restricted   =   OUT.varianceSum_restricted + OUT.errors_restricted(:,j) * OUT.errors_restricted(:,j)';
    end
    OUT.variance_restricted  =   ((T-l)^(-1)) * OUT.varianceSum_restricted;
    zzsum_restricted           =   z_restricted(1,:)' * z_restricted(1,:);
    for j=1:(T-l),% Estimate Standard Errors
        zzsum_restricted   =   zzsum_restricted + z_restricted(j,:)' * z_restricted(j,:);
    end
    [e, OUT.sigma_restricted] = checkcov(OUT.variance_restricted,'sqrt');
    OUT.stErrors_restricted       =    sqrt(diag(OUT.variance_restricted)*diag(inv(zzsum_restricted))');
%     if intercept==0
%         OUT.stErrors_restricted = cat(2, 0*OUT.stErrors_unrestr(:,1), OUT.stErrors_unrestr);
%         OUT.b_restricted = [0*OUT.b_restricted(:,1) OUT.b_restricted];
%     end 
    OUT.y0  = cat(1, OUT.y0_unrestr, OUT.y0_restricted);
    OUT.yMean  =  cat(1, OUT.yMean_unrestr, OUT.yMean_restricted);
    OUT.y   =   cat(1, OUT.y_unrestr, OUT.y_restricted);
    OUT.b   =   cat(1, cat(2,OUT.b_unrestr,zeros(N-d,d)), OUT.b_restricted(:,1:end-(N-d)));
    OUT.stErrors       =    cat(1, cat(2,OUT.stErrors_unrestr,zeros(N-d,d)), OUT.stErrors_restricted(:,1:end-(N-d)));
    OUT.sigma          = cat(1, cat(2,OUT.sigma_unrestr,zeros(N-d,d)),cat(2,OUT.b_restricted(:,end-(N-d)+1:end),OUT.sigma_restricted));
else
    switch block_order
        case 'macro_first'
            z = mylagmatrix(y(1:end-d,:),l)';
            if intercept==0
                z = z(2:end,:);
            end
            z = [z; y(end-(d)+1:end,l:end)]';
        case 'pc_first'
            z = mylagmatrix(y(d+1:end,:),l)';
            if intercept==0
                z = z(2:end,:);
            end
            z = [y(1:d,l:end);z]';
    end
    z = z(1:end-1,:);
    
    OUT.y0  = y(:,1);
    OUT.yMean  = mean(y,2);
    OUT.y   =   y(:,(l+1:end));
    OUT.b   =   OUT.y * z * inv(z'*z);% Estimate coefficients
    OUT.varianceSum   =   zeros(N);% Preallocate variance
    for j=1:(T-l),% Estimate variance and errors
        OUT.errors(:,j)=OUT.y(:,j)-OUT.b*z(j,:)';
        OUT.varianceSum   =   OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
    end
    OUT.variance  =   ((T-l)^(-1)) * OUT.varianceSum;
    zzsum           =   0*z(1,:)' * z(1,:);
    for j=1:(T-l),% Estimate Standard Errors
        zzsum   =   zzsum + z(j,:)' * z(j,:);
    end
    [e, OUT.sigma] = checkcov(OUT.variance,'sqrt');
    OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
end 
% if intercept==0
%     OUT.stErrors = cat(2, 0*OUT.stErrors(:,1), OUT.stErrors);
%     OUT.b        = cat(2, 0*OUT.b(:,1), OUT.b);
% end



% OUT.stErrorMatrix  =    diag(reshape(OUT.stErrors',[(N*l+1) * N 1]));
% OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% OUT.stErrMatrixNo1 =    diag(reshape(OUT.stErrors(:,2:end)',[(N*l) * N 1]));



