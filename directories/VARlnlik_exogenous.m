function llk = VARlnlik_exogenous(y,z,params,std_b)
 
% Check dimensions
[T,N] = size(y);
if T<N, y=y'; end % time in line, variables in columns
[~,N] = size(y);
 
% Collect parameters
params = reshape(params,N,[]); 
b = params(1:N,1:end-N);
sig = params(1:N,end-N+1:end);
 
  
% Compute the likelihood --------------------------------------------------
llk = VARllkiterfast(y,z,b,sig); 
[r c] = size(b(:,N+1:end-5)); 
lags = c/4;     
ss = inv(z(:,N+2:end-4)'*z(:,N+2:end-4)); 
meanss = mean(reshape(sqrt(diag(ss)),[],lags),2)'; 
ss = repmat(repmat(meanss,N,1),1,lags); 
ss1 = .5*sqrt((reshape(repmat(1./([1:lags].^2),4*N,1),N,[])));
lgLkhPenalty = log(normpdf(b(:,N+2:end-4),0,(ss.*ss1))); 
if any(any(isinf(lgLkhPenalty)))
    while any(any(isinf(lgLkhPenalty)))==1
        ss1(isinf(lgLkhPenalty)==1) = 2*ss1(isinf(lgLkhPenalty)==1);
        lgLkhPenalty = log(normpdf(b(:,N+2:end-4),0,(ss.*ss1)));
    end
end
llk = llk - sum(sum(lgLkhPenalty)); 
% llk = llk +  

    function llk_p = VARllkiterfast(y,z,phi_p,sig_p)
        [ty,ny]   = size(y); 
        errVar    = (y' - (phi_p*z'))';
        logDetSig = log(det(sig_p*sig_p'));
        invSigSq  = inv(sig_p*sig_p');
        llk_p     = sum(sum(.5*errVar*invSigSq.*errVar,2)+ ny*.5*log(2*pi)+ .5*logDetSig);
    end
end