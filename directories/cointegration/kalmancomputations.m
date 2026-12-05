function out = kalmancomputations(y, a, b, sigmaSquare, mu, phi, psiSquare, xPrev, pPrev,options,N)
% For the following state space form:
% y(t)      =   a(t) + b(t) * x(t) + sigma * epsilon(t)         (1a)
% x(t)      =   c(t) + phi(t) * x(t-1) + psi * eta(t)           (1b)
% GOAL: Performs :
% 1) the computations for one step of the kalman filter
% iterations
% The state space form is the following:
% y =
% 2) the loglikelihood of based on the prediction error decomposition.
% the loglikelihood for of a multivariate normal distribution
% the loglikelihood can be expressed as:
% loglik = - (0.5*T*N)*log(2*pi)-0.5*SUM(log(|var|)-0.5*SUM(error'* inv(var)
% * error)= - (0.5*T*N)*log(2*pi)-
% Where
% T = the time length of the data;
% N = number of variables in data;
% Since |var| = |chol(var)'|*|chol(var)|=(PROD(diag(chol(var))))²

% INPUTS
% OTPUTS: later
% AUTHORS: Hans Dewachter and Leonardo Iania
xPrd   =   mu + phi * xPrev;
yErr   =   y - a - b * xPrd;
try
    pPrd       = (phi * pPrev * phi' + psiSquare);
    pPrdChol   = chol(pPrd)';
    pPrPsdTest = 0;
catch
    [pPrPsdTest,pPrd,pPrdChol]=   checkcov(phi * pPrev * phi' + psiSquare);
end
ff    =   pPrd * b';
try
    f        = b * ff + sigmaSquare;
    fChol    = chol(f)';
    fPsdTest = 0; 
catch
    [fPsdTest,f,fChol]  =   checkcov(b * ff + sigmaSquare);
end
% fInv    =   (eye(length(fChol))/fChol')*(eye(length(fChol))/fChol);%inv(fChol')*inv(fChol); % by the identity inv(A*B)= inv(B)*inv(A) %(f\eye(length(f)));
fInv    = (f\eye(length(f)));
k       =   ff * fInv; 
xUpd    =   xPrd + k * yErr;
%         [pUpdPsdTest,pUpd,pUpdChol] =   checkcov(pPrd - k * b * pPrd);
pUpd = pPrd - k * b * pPrd;
out.logLik                  =  -(0.5*numel(yErr))*log(2*pi) - log(prod(diag(fChol)))-...
    0.5*(yErr'* fInv * yErr); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
out.xPrd = xPrd;
out.pPrd = pPrd;
out.xUpd = xUpd;
out.pUpd = pUpd;
out.f    = f;
out.fInv = fInv;
out.fChol= fChol;
out.yErr = yErr;
out.k    = k;



% matrixes            =   reshapematr(xUpd,length(y));
% xUpdEig             =   eigenvaluetest(matrixes.cm,cap);
% matrixes            =   reshapematr(xUpd,length(y));
% xUpdEig             =   eigenvaluetest(matrixes.cm,cap);

% alternative formula to express pUpd as sum of two positive semi-definite
% matrixes
% x=eye(length(pPrd))-k*h;
% pUpd=((x*pPrd*x'+k*sigmaSquare*k')+(x*pPrd*x'+k*r*k')')/2;
% pUpd=((pPrd-k*h*pPrd)+(pPrd-k*h*pPrd)')/2;
% out.loglik                 = -(0.5*N)*log(2*pi) - 0.5*log(det((f)))-...
%                                 0.5*(yErr'* inv(f)* yErr);
%out.loglik1 -out.loglik

