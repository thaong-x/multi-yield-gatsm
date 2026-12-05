
    function [invM,detM,p,s,rc] = inv_det_opt(M)
    %            
    %   The determinant of a matrix and a set of pivot array are
    %      found by matrix order condensation. As by-product the
    %      inverse matrix is found by matrix order condensation.
    %       ---- Optimal Scheme.
    %   F.C. Chang   12/15/15
    
             k = 0; N = size(M,1); mA = max(abs(M(:)));     % N,M,
             nM = M;  mM = [ ];  iM = [ ];           % k,nM,mM,iM, 
             r = [ ];  c = [ ];   s = 1;    p = [ ];
        for  k = 1:N,  n = N-k+1; 
             [mp,rcm] = max(abs(nM(:)));
             [ri,ci] = ind2sub([n,n],rcm);   rci = [ri;ci];
             rx = setdiff([1:n],ri); cx = setdiff([1:n],ci);
             ro = setdiff([1:N],r);  co = setdiff([1:N],c);
             r = [r,ro(ri)];  c = [c,co(ci)];   rc = [r;c];
             P = nM(rcm);    iP = 1/P;      p = [p,P];
          if mp/mA < 1.e-10, disp('Given matrix is singular !');
             detM = 0; invM = NaN;  p; s; rc;   return, end;
             s = s*(-1)^(ri+ci);                  % k,rci,rc,P,iP,
             nM = nM(rx,cx)-nM(rx,ci)*iP*nM(ri,cx);
             mM = M(r,c);
             V = -iM*mM(1:k-1,k);  U = -mM(k,1:k-1)*iM;
             iM = blkdiag(iM,0)+[V;1]*iP*[U,1];        % nM,mM,iM,
        end; 
             detM = prod(p)*s; invM(c,r) = iM; % rc,s,p,detM,invM,


