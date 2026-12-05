function out = statevaranalysis(mu,phi,psi,x0,a,b,e,TiR,TvD,model,varargin)
% For the model

% y(t) = a + b*x(t) + error(t)
% x(t+1)= mu + phi * x(t) + error(t)
% with dim (y(t))= n and dim (x(t))= k

% INPUTS:
% mu  : k x 1
% phi : k x k
% psi : k x k
% x0  : k x 1
% a   : n x 3
% b   : n x k
% e   : T x k
% model : 3 x 1 vector of 0 and 1
%   model(1) = 1 : do the historical decomposition
%   model(2) = 1 : do the impulse response
%   model(3) = 1 : do the variance decomposition

% ------------ Important dimesions --------------
% nY : # of elements of y(t);
% nX : # of elements of x(t);
[n k] = size(b);
% ------------ Preallocation ---------------------

% ------------ Adjust some inputs  ---------------
  
 
% x0      = repmat(x0,1,k);
% mu      = repmat(mu,1,k);
% a       = repmat(a,1,k)/k;
% out.a   = a; 
% ----- Perform the three VAR based analysis ------


if (model(1) == 1)  %
    x0      = repmat(x0,1,k)/k;
    mu      = repmat(mu,1,k)/k;
    
    %% do the Historical Decomposition
    %  T : # of observations points
    T    = length(e);
    out.histDec     = zeros(n,k,T); % out.histDec(1,:,j) = contribution of k shocks to the the movements of the 1st variable at time j
    out.histOriginal= zeros(n,k,T);
    out.histDetComp = zeros(n,k,T);
    out.xHistDec    = zeros(k,k,T);
    out.xDetComp    = zeros(k,k,T);
    out.xOriginal   = zeros(k,k,T);
%     xHistDec        = diag(diag(x0));
    xHistDec        = zeros(k,k);
%     xHistDecSum     = zeros(k,k);
    jXDetComp       = x0;
    eHistDec        = e * (eye(k)/psi)';    
    out.stdShocks   = eHistDec;   
    for j = 1:T  
        % get the expected value of x 
        jXDetComp               = mu + phi * jXDetComp;
%         jXDet                 = diag(diag(mu)) + phi * jXDet;
        xHistDec                =  phi * xHistDec + psi * diag(eHistDec(j,:));
%         xHistDec              = diag(diag(mu)) + phi * xHistDec + psi * diag(eHistDec(j,:));
        xHistDecSum             = xHistDec; %+ xHistDecSum; 
        out.xDetComp(:,:,j)     = jXDetComp;
        out.xHistDec(:,:,j)     = xHistDec;    
        out.xOriginal(:,:,j)    = jXDetComp + xHistDecSum; 
%         out.histDetComp(:,:,j)  = a + b * jXDetComp;
%         out.histDec(:,:,j)      = b * xHistDec;
        out.histOriginal(:,:,j) = out.histDetComp(:,:,j) + out.histDec(:,:,j);
    end  
end




% if (model(1) == 1)  % % do the Historical Decomposition
%     %  T : # of observations points
%     T    = length(e);
%     out.histDec     = zeros(n,k,T); % out.histDec(1,:,j) = contribution of k shocks to the the movements of the 1st variable at time j
%     out.xHistDec    = zeros(k,k,T); 
%     xHistDec        = diag(diag(x0));
%     eHistDec        = e * (eye(k)/psi)';    
%     out.stdShocks   = eHistDec;
%     for j = 1:T  
%         xHistDec            = diag(diag(mu)) + phi * xHistDec + psi * diag(eHistDec(j,:));
%         out.xHistDec(:,:,j) = xHistDec;
%         out.histDec(:,:,j)  = a + b * xHistDec;
%     end 
% end
if (model(2) == 1)  % do the Impulse  Response
    out.impResp         = zeros(n,k,TiR); 
    out.xImpResp        = zeros(k,k,TiR);
    xImpResp            = zeros(k,k);
    xImpRespPrev        = xImpResp;
    xImpResp            = phi * xImpRespPrev + inv(diag(diag(psi))) * psi * eye(k);
%     out.impResp(:,:,1)  = b * xImpResp;
    out.xImpResp(:,:,1) = xImpResp;
    for j = 2:TiR 
        xImpRespPrev        = xImpResp; 
        xImpResp            = phi * xImpRespPrev;
        out.xImpResp(:,:,j) = xImpResp;
%         out.impResp(:,:,j)  = b * xImpResp;
    end
end
if (model(3) == 1)  % do the Forecast Error Variance Decomposition
%     out.measVarDec  = zeros(n,k,TvD);
    out.stateVarDec = zeros(k,k,TvD);
%     measVarDec      = zeros(n,k);
    stateVarDec     = zeros(k,k);
%   out.varDec(1,:,1) = variance in the forecast of the first variable due to all the k state variables 
    vecPsi  = reshape(psi,[],1); % Put all elemnts of psi in a column vector
    prodPsi = (kron(eye(size(phi,2)),ones(size(phi,2))).*(vecPsi*vecPsi'));% These are the elements of vecPsi that should be different from zero
    kronPhi = kron(eye(size(phi,2)),phi);
%     kronB   = kron(eye(size(b,2)),b);
    for j = 1:TvD 
        stateVarDec                 = stateVarDec + reshape(diag(((kronPhi^(j-1))*prodPsi*(kronPhi^(j-1))')),k,[]);
        out.stateVarDec(:,:,j)      = stateVarDec./repmat(sum(stateVarDec,2),1,k);
%         measVarDec                  = measVarDec + reshape(diag(kronB*((kronPhi^(j-1))*prodPsi*(kronPhi^(j-1))')*kronB'),(size(b,1)),[]);
%         out.measVarDec(:,:,j)       = measVarDec./repmat(sum(measVarDec,2),1,size(b,2));
    end
%% Uncomment this part below if you want to compute the varianceh decomposition in a different way
%     out.measVarDec1  = zeros(n,k,TvD);
%     out.stateVarDec1 = zeros(k,k,TvD);
%     measVarDec1      = zeros(n,k);
%     stateVarDec1     = zeros(k,k);   
%     
%     % Do the variance decomposition for the measurement equation
%     for j = 1:n
%         for jj = 1:k
%             mseTrEq          = zeros(k,k);
%             mseMeasEq        = zeros(n,n);
%             for jjj = 1:TvD
%                 transEq     = phi^(jjj-1) * psi(:,jj)*psi(:,jj)'* (phi^(jjj-1))';
%                 mseTrEq     = transEq + mseTrEq;
%                 measEq      = b*transEq*b';
%                 mseMeasEq   = measEq + mseMeasEq;
%                 out.measVarDec1(:,jj,jjj)   = diag(mseMeasEq);
%             end
%         end 
%     end
%     for jjj = 1:TvD
%         out.measVarDec1(:,:,jjj) = out.measVarDec1(:,:,jjj)./repmat(sum(out.measVarDec1(:,:,jjj),2),1,k); 
%     end
%% End Uncomment
    
    
end