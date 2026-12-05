function [e,y,z] = checkcov(x,modelname)
% 1) Transform the variance covariance matrix in a symmetric one
x = (x+x')/2;
% 2) Check that x is positive semi-definite
% Use an approximation procedure to find a matrix E of "small" norm and c
%  L, and D such that  x+E is Positive Definite, and
%      x+E = L*D*L'
%  Reference: xill, Murray, and Wright, "Practical Optimization", p111.
%  Author: Brian Borchers (borchers@nmt.edu)
%  n gives the size of the matrix.
n       =   size(x,1);
%  gamma, zi, nu, and beta2 are quantities used by the algorithm.
diagx   =   diag(x);
C       =   diag(diagx);
gamma   =   max(diagx);
beta2   =   max([gamma, max(max(x-C))/max([1,sqrt(n^2-1)]), 1.0E-8]);
%  Initialize diag(C) to diag(x).
% C=diag(diag(x));
%  Loop through, calculating column j of L for j=1:n
L       =   zeros(n);
D       =   zeros(n);
E       =   zeros(n);
theta   =   zeros(1,n);
bb      =   1;
ee      =   2:n;
C(ee,1)=x(ee,1);
if (n == 1)
    theta(1)=0;
else
    theta(1)=max(abs(C(ee,1)));
end
D(1,1)  =   max([eps,abs(C(1,1)),theta(1)^2/beta2]');
% Update E.
E(1,1)  =   D(1,1)-C(1,1);
ind     =   ((n+1)+1 : n+1 : n*n)';
C(ind)  =   C(ind)-(1/D(1,1))*C(ee,1).^2;
for j=2:n-1,
    bb      =   1:j-1;
    ee      =   j+1:n;
    L(j,bb) =   C(j,bb)./diag(D(bb,bb))';       %  Calculate the jth row of L.
    C(ee,j) =   x(ee,j)-(L(j,bb)*C(ee,bb)')';   %  Update the jth column of C.
    theta(j)=   max(abs(C(ee,j)));             % Update theta.
    D(j,j)  =   max([eps,abs(C(j,j)),theta(j)^2/beta2]');    %  Update D
    E(j,j)  =   D(j,j)-C(j,j);                   % Update E.
    ind     =   (j*(n+1)+1 : n+1 : n*n)';
    C(ind)  =   C(ind)-(1/D(j,j))*C(ee,j).^2;
end
j   =   n;
bb  =   1:j-1;
ee  =   j+1:n;
if n > 1    %  Calculate the jth row of L.
    L(j,bb)=C(j,bb)./diag(D(bb,bb))';
end
%  Update the jth column of C.
theta(j)= 0; % Update theta.
D(j,j)  = max([eps,abs(C(j,j)),theta(j)^2/beta2]'); %  Update D
E(j,j)  = D(j,j)-C(j,j); % Update E.
ind     = [j*(n+1)+1 : n+1 : n*n]';
C(ind)  = C(ind)-(1/D(j,j))*C(ee,j).^2;
ind     = [1 : n+1 : n*n]';
L(ind)  = 1;
if nargout==3 || nargin==1
    e   =   any(diag(E));
    y   =   L * D * L';
    z   =   L * sqrt(D);
elseif nargout==2 || nargin==2
    switch modelname
        case 'variance'
            y = L*D*L';
            e = any(diag(E));
        case 'sqrt'
            y = L * sqrt(D);
            e = any(diag(E));
        case 'triang'
            e = L;
            y = diag(sqrt(D));
    end
else
    e = any(diag(E));
end

