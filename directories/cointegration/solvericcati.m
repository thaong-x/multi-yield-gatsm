function p0_0 = solvericcati(b, sigmaSquare, phi, psiSquare, pPrev, Diff, Count,mdsp)

% GOAL : solve the riccati equation for the error covariance matrix for the
% State Space system:
% y(t) = a + b * x(t-1) + sigma * e1
% x(t) = mu + phi * x(t-1) + psi * e2
% INPUT:
% OUTPUT:
% REFERENCES:

% 25 Feb 2008
% First make sure that the variance covariance matrixes are p.s.d.
condition1 = 1;
condition2 = 1;
counter    = 0; 
indicator = [mdsp.stationary_rFactors ones(1,mdsp.untitVar)];

 
% try
%     pPrevChol = chol(pPrev([1:mdsp.statStationaryNoLags end-mdsp.untitVar+1:end],...
%         [1:mdsp.statStationaryNoLags  end-mdsp.untitVar+1:end]))';
% catch
%     p0_0    = inf;
%     return
% end
% try
%     psiSquareChol   =   chol(psiSquare([1:mdsp.statStationaryNoLags end-mdsp.untitVar+1:end],...
%         [1:mdsp.statStationaryNoLags  end-mdsp.untitVar+1:end]))';
% catch
%     p0_0    = inf;
%     return 
% end 
while (condition1==1) && (condition2==1)
    counter = counter + 1;
    pPrd    = zeros(mdsp.stateVar);
%     pPrd(indicator>0,indicator>0)  =   phi(indicator>0,indicator>0) * pPrev(indicator>0,indicator>0) * phi(indicator>0,indicator>0)' + psiSquare(indicator>0,indicator>0);
    pPrd  =   phi * pPrev * phi' + psiSquare;
    ff    =   pPrd * b';
    try
        f           = b * ff + sigmaSquare;
        fChol       = chol(f)';
        fPsdTest    = 0;
    catch
        p0_0    = inf;
        return 
    end
%     explCond = (norm(pPrd)>=1e+10)||(norm(fChol)>=10e+2);
    explCond =0;
    if (explCond) 
        p0_0    = inf;
        break
    else
        fInv    =   (eye(length(fChol))/fChol')*(eye(length(fChol))/fChol);%inv(fChol')*inv(fChol); % by the identity inv(A*B)= inv(B)*inv(A) %(f\eye(length(f)));
        try
            pUpd        = pPrd - ff * fInv * ff';
            pUpd        = (pUpd+pUpd')/2;
            pUpdChol    = chol(pUpd(indicator>0,indicator>0))';
        catch
            p0_0    = inf; 
            return 
        end
        condition1  =   (counter < Count);
       try 
        condition2  =   0;%(abs(norm(pUpd) - norm(pPrev)) > Diff);
       catch
           p0_0    = inf;
           return
       end
       pPrev       =   pUpd;
       p0_0        =   pPrev;
    end    
end
