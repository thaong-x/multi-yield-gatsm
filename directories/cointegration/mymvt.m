function out = mymvt(x,mu,cholSigma,df,cases)
k = size(cholSigma,1);
switch cases
    case 'draw'
        out = mu + (cholSigma*normrnd(0,1,k,1))*...
            sqrt(df/chi2rnd(df));
    case 'pdf'
        Z = (x-mu)' / (cholSigma');
        logSqrtDetC = sum(log(diag(cholSigma)));
        logNumer = -((df+k)/2) .* log(1+sum(Z.^2, 2)./df);
        logDenom = logSqrtDetC + (k/2)*log(df*pi);
        out = (gammaln((df+k)/2) - gammaln(df/2) + logNumer - logDenom);
    otherwise
        disp('given wrong input for "cases", use "draw" or "pdf"')
end
end

