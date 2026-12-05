function [X_smooth, V_smooth, X_draws ]= kalmanffwbkw(y, a, b, sigma, mu, phi, psi, xPrev, pPrev,draws, mdsp)
draws = 2000;
[n, k] = size(y);
if n > k, y=y';end
s = length(psi);
sigmaSquare = sigma*sigma';
psiSquare   = psi*psi';
% Preallocation
X_latent = zeros(2,s);
X_prex = zeros(2,s);

P_smooth = zeros(2,2,s);
P_tt_1     = zeros(2,2,s);
P_up     = zeros(2,2,s);
nanInd  = eye(k);
nanInd(isnan(y(:,1)),:)=[];
X_prex(:,1)=xPrev(end-1:end); 

[xPrev, pPrev, jP_smooth, jP_tt_1, jP_up, ~, ~]=  kalmansteps(y(~isnan(y(:,1)),1),nanInd*a, nanInd*b, ...
    nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
X_latent(:,1) = xPrev(end-1:end);
P_smooth(:,:,1) = jP_smooth;
P_tt_1(:,:,1)     = jP_tt_1;
P_up(:,:,1)     = jP_up;
for j=2:n           % other steps
    nanInd  = eye(k);
    nanInd(isnan(y(:,j)),:)=[];
    [xPrev, pPrev, jP_smooth, jP_tt_1, jP_up, jX_pr, ~]=  kalmansteps(y(~isnan(y(:,j)),j),nanInd*a, nanInd*b, ...
        nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
    %             [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmanstepssparse(y(~isnan(y(:,j)),j),sparse(nanInd*a), sparse(nanInd*b), ...
    %                 sparse(nanInd*sigmaSquare*nanInd'), sparse(mu), sparse(phi), sparse(psiSquare), xPrev, sparse(pPrev),mdsp); % step 1
    X_prex(:,j)     = jX_pr; 
    X_latent(:,j)   = xPrev(end-1:end);
    P_smooth(:,:,j) = jP_smooth;
    P_tt_1(:,:,j)   = jP_tt_1;
    P_up(:,:,j)     = jP_up; 
end
% Backward Kalman F

% Preallocation
X_smooth = zeros(2,n); 
X_smooth_draws = zeros(2,n,draws); 
V_smooth = zeros(2,2,n);
X_draws = zeros(2,n,draws); 
X_smooth(:,n) = X_latent(:,end); 
V_smooth(:,:,n) = P_up(:,:,end); 
X_draws(:,n,:) = permute(mvnrnd(X_smooth(:,n),V_smooth(:,:,n),draws),[2,3,1]); 

for j = n-1:-1:1
    S = P_up(:,:,j)*inv(P_tt_1(:,:,j+1));
    X_smooth(:,j) = X_latent(:,j)  + S*(X_smooth(:,j+1)-X_prex(:,j+1));
%     S = P_up(:,:,j+1)*inv(P_tt_1(:,:,j+1));
%     X_smooth(:,j) = X_latent(:,j)  + S*(X_smooth(:,j+1)-X_prex(:,j+1));
    X_smooth_draws(:,j,:) = permute(repmat(X_latent(:,j),1,draws)  + S*(permute(X_draws(:,j+1,:),[1,3,2])-repmat(X_prex(:,j+1),1,draws)),[1 3 2]);
%     X_smooth_draws(:,j,:) = permute(repmat(X_latent(:,j),1,draws)  + S*(permute(X_draws(:,j+1,:),[1,3,2])-repmat(X_prex(:,j+1),1,draws)),[1 3 2]);
%     V_smooth(:,:,j) = P_up(:,:,j)-S*(P_tt_1(:,:,j+1)-V_smooth(:,:,j+1))*S';
    V_smooth(:,:,j) = P_up(:,:,j)-S*P_up(:,:,j)';
    [~,V_smooth(:,:,j) ,~] = checkcov(V_smooth(:,:,j),'variance'); 
%     X_draws(:,j) = mvnrnd(X_smooth_draws(:,j),V_smooth(:,:,j)); 
    X_draws(:,j,:) = reshape(mvnrnd(reshape(permute(X_smooth_draws(:,j,:),[1 3 2]),[],1),kron(eye(draws),V_smooth(:,:,j))),2,[]); 
%     X_draws(:,j,:) = X_smooth_draws(:,j,:); 
     
end   
    function [xUpd, pUpd, p_smooth, p_tt_1, p_up, x_pr, cond]= kalmansteps(yStp, aStp, bStp, sigmaSquareStp,...
            muStp, phiStp, psiSquareStp, xPrevStp, pPrevStp,modSpec,N)
        xPrd    =   muStp + phiStp * xPrevStp; 
        yErr    =   yStp - aStp - bStp * xPrd;
        ind = [modSpec.stationary_rFactors ones(1,modSpec.untitVar)]; 
        jpPrevStp = pPrevStp(ind>0,ind>0); 
        jphiStp = phiStp(ind>0,ind>0); 
        jpsiSquareStp = psiSquareStp(ind>0,ind>0); 
        jpPrd   = jphiStp *jpPrevStp *  jphiStp' + jpsiSquareStp;
        jpPrd    = (jpPrd+jpPrd')/2;
        jbStp = bStp(:,ind>0); 
        ff      =   jpPrd * jbStp';
        f       = jbStp * ff + sigmaSquareStp; 
        fPsdTest = 0; 
        fChol = [];
        fInv  = f\eye(length(f));
        gain  =   ff * fInv;
        xErr = zeros(size(xPrd,1),1); 
        xErr(ind>0,:) = gain * yErr; 
        xUpd  =   xPrd + xErr; 
        pUpd   = zeros(size(pPrevStp,1),size(pPrevStp,2)); 
        jpUpd  =   jpPrd - gain * jbStp *jpPrd; %(eye(size(pPrd,1)) - gain * bStp) * pPrd;%
        jpUpd = (jpUpd + jpUpd')/2; 
         pUpd(ind>0,ind>0) = jpUpd; 
        p_smooth = jpPrd(end-1:end,end-1:end)/(jpUpd(end-1:end,end-1:end)); 
        p_tt_1 = jpPrd(end-1:end,end-1:end); 
        p_up = jpUpd(end-1:end,end-1:end); 
        x_pr = xPrd(end-1:end);  
        logLik=  -(0.0*numel(yErr)) * log(2*pi) - 0.5*log(det(f)) - 0.5*((yErr' *  fInv) * yErr); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
        cond  = (fPsdTest)||(isnan(logLik)); 
    end
end 


