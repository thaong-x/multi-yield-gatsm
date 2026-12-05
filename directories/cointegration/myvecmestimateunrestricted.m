function OUT = myvecmestimateunrestricted(y,y_lags,l,zero_restrictions, intercept,block_order)

[N,T]   =   size(y);
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y

if zero_restrictions
    z = [ones(size(y_lags,1),1) y_lags]';
    if intercept==0
        z = z(2:end,:);
    end
    z_unrestr = z';
    z_unrestr = z_unrestr(1:end-1,:);
    OUT.y0_unrestr  = y(1:end,1);
    OUT.yMean_unrestr  = mean(y(1:end,:),2);
    OUT.y_unrestr   =   y(1:end,(l+1:end));
     
    BB = [];
    for ll = 1:size(OUT.y_unrestr,1)
        [B,FitInfo]  = lasso(z_unrestr,OUT.y_unrestr(ll,:),'Alpha',0.5,'CV',10);
        [B1,FitInfo1]  = lasso(z_unrestr,OUT.y_unrestr(ll,:),'Alpha',0.5);
        sumMse = (FitInfo1.MSE/std(FitInfo1.MSE)).^2+(FitInfo.MSE/std(FitInfo.MSE)).^2;
        BB = [BB; 0*FitInfo.Intercept((sumMse == min(sumMse))>0) B(1:end,(sumMse == min(sumMse))>0)'];
    end  
    OUT.b_unrestr   =  BB;% Estimate coefficients
    
    
    OUT.b_unrestr   =   OUT.y_unrestr * z_unrestr * inv(z_unrestr'*z_unrestr);% Estimate coefficients
    OUT.varianceSum_unrestr   =   zeros(N);% Preallocate variance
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
    OUT.y0  = OUT.y0_unrestr;
    OUT.yMean  =   OUT.yMean_unrestr;
    OUT.y   =   OUT.y_unrestr;
    OUT.b   =  OUT.b_unrestr;
    OUT.stErrors       =    OUT.stErrors_unrestr;
    OUT.sigma          = OUT.sigma_unrestr;
else
    switch block_order
        case 'macro_first'
            z = mylagmatrix(y(1:end,:),l)';
            if intercept==0
                z = z(2:end,:);
            end
            z = [z; y(end+1:end,l:end)]';
        case 'pc_first'
            z = mylagmatrix(y(1:end,:),l)';
            if intercept==0
                z = z(2:end,:);
            end
            z = [z]';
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



