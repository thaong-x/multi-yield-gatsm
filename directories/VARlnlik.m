function llk = VARlnlik(y,params,penalty_complex_eigenvalues)

% Check dimensions
[T,N] = size(y);
if T<N, y=y'; end % time in line, variables in columns
[~,N] = size(y);

% Collect parameters
c_p   = params(1:N);
phi_p = reshape(params(N+1:N+N^2),N,N);
sig_p = reshape(params(N+N^2+1:end),N,N);

% Check if system is non-stationary and return very bad likelihood if yes
% (see below for penalty for complex eigenvalues)--------------------------
if any(abs(eig(phi_p))>=0.999)
    llk = 10e10;
    return
end

% Compute the likelihood --------------------------------------------------
llk = VARllkiterfast(y,c_p,phi_p,sig_p); 

% penaly for complex eigenvalues
if penalty_complex_eigenvalues
    %penalty = sum(abs(imag(eig(phi_p))*1000));
    penalty = sum((imag(eig(phi_p))*100).^2);
    llk = llk + penalty;
end

    function llk_p = VARllkiterfast(y,c_p,phi_p,sig_p)
        [ty,ny]   = size(y);
        errVar    = (y(2:end,:)' - (c_p*ones(1,ty-1) + (phi_p)*y(1:end-1,:)'))';
        logDetSig = log(det(sig_p*sig_p'));
        invSigSq  = inv(sig_p*sig_p');
        llk_p     = sum(sum(.5*errVar*invSigSq.*errVar,2)+ ny*.5*log(2*pi)+ .5*logDetSig);
    end
end