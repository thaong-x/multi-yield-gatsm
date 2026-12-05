function Osign = selectionrotationmatrix(Prop,options,c_p,phi_p,sig_p)
% Function selecting eligible structural VAR models based on sign
% restrictions. Also computes IRFs. In order to find a candidate rotation
% matrix, it uses the QR decomposition of an (n x n) matrix of NID(0,1)
% random variables, as in:
% 
% - Rubio-Ramirez, J. F., D. F. Waggoner, and T. Zha. 2010. "Structural
%   vector autoregressions: theory of identification and algorithms for
%   inference" Review of Economic Studies, vol. 77, pp. 665-696.
%
% Author: Arnoud Stevens (based on original work of Christiane Baumeister)
% Modifications: Bruno De Backer
%
% Inputs:
%
% Outputs: IRFs

% Options
l = Prop.l;
n = Odata.n;
A_models = Prop.SignS;
Ss = Prop.Ss;                 
h = Prop.h;
ni = length(fieldnames(Prop.SignR));

% Keep drawing candidate rotation matrices until "A_models" of them satisfy
% the sign restrictions
irfM = zeros(n,l,n,A_models);
count=0; % number of draws for candidate rotation matrices
tel=0; % keep drawing until "tel" equals "A_models"
while tel<A_models
    count=count+1;
    
    % Generate rotation matrix by QR decomposition of draw from
    % multivariate normal (Rubio-Ramirez, Waggoner and Zha, 2010)  
    KK=normrnd(0,1,n,n);        % draws an n x n matrix from a standard normal distribution
    [QQ,RR]=qr(KK);             % QR decomposition: Q is a (candidate) rotation matrix                               
    for ii=1:n
        if RR(ii,ii)<0
            QQ(:,ii)=-QQ(:,ii); % normalize the elements in Q such that the diagonal entries of R are positive (see C. Baumeister slide 21)
        end
    end
    
    % Candidate impact matrix
     TT = sig_p*QQ';
     
    % Computation of IRFs
        %manipulate input
        Prop1=Prop;
        Prop1.shockSt=0; %0: 1 st dev shock  %1: Unit shock
        Prop1.irfPl=0;   %0: Demeaned IRFs  %1; non-demeaned IRFs
        %calculate
        betaRB = [c_p, phi_p];
        Oirf = irf_sign_restriction(Prop1,options.mdl.nfct,betaRB,TT);
        irf(:,:,:) = Oirf.IRFs;
    %normalization IRFs to check positive and negative shocks
    co=zeros(Ss+h,n,n); %matrix of normalized IRFs for the periods of interest
    for ii=Ss:Ss+h      %for each IRFs period of interest
        for jj=1:n          %for each variables
            for kk=1:n          %for each shock
                co(ii-(Ss-1),jj,kk)=irf(jj,ii,kk)/irf(1,Ss,kk); % in C. Baumeister, slide 24: "divide each column by the first element"
            end
        end 
    end
    
    %create a shock index matrix
    Shock_index=zeros(1,n);             %*column index = shock under consideration       
                                        %*each column contains a label refering to one of the structural shocks ->
                                        %  ->column content = structural interpretation of shock under consideration
    %loop to find the shock indices
    for ii=1:n         %for each shock under consideration
        co1(:,:)=co(:,:,ii);
        for jj=1:ni          % for each structural shock interpretation  
            str1=num2str(jj);
            eval(['PP=Prop.SignR.S' str1 ';'])
            STRSTR='';
            
            %check if shock under consideration corresponds to structural
            %shock interpretation
            for kk=1:h+1;       %for each IRFs period of interest
                strA=num2str(kk);
                                %for each variable on which we impose a restriction
                %first variable on which we impose restriction
                    strB=num2str(cell2mat(PP(1,1)));
                    strC=num2str(cell2mat(PP(1,2)));
                    STRSTR=cat(2,STRSTR,' co1(',strA,',',strB,')',strC);
                %others:
                for ll=2:size(PP,1);    
                    strB=num2str(cell2mat(PP(ll,1)));
                    strC=num2str(cell2mat(PP(ll,2)));
                    STRSTR=cat(2,STRSTR,' && co1(',strA,',',strB,')',strC);
                end
            end
            
            %if shock under consideration corresponds to structural shock
            %interpretation -> match label of the second with index of the
            %first
            if eval([STRSTR])
            Shock_index(1,ii)=10^(jj-1);
            end
        end   
    end
    clear co co1
    
    %check whether we should accept the draw
    %(is each structural shock identified by at most one considered shock?)
    %If accepted: reorder irf matrix
    indexSUM = sum(Shock_index);
    labelSUM = 0;
    for ii=1:ni
        labelSUM=labelSUM+10^(ii-1);
    end
    
    if indexSUM == labelSUM
       tel=tel+1; % one more draw accepted
       for ii=1:ni
           label=10^(ii-1);
           xx=find(Shock_index==label);
           irfM(:,:,ii,tel)=irf(:,:,xx);
       end
    end
end
disp(['Number of full identifications: ' num2str(tel)])
disp(['Total number of draws and rotations: ' num2str(count)])

% Normalization of the signs (to compute afterwards averages, min and max)
% In C. Baumeister codes, slide 24: "we have to undo this normalization" (of the IRFs) 
for ii=1:A_models       %for each Monte Carlo simulation
    for jj=1:ni             %for each structural shock interpretation
        str1=num2str(jj);
            eval(['NN=Prop.SignN.S' str1 ';'])
        str2=num2str(ii);
        str3=num2str(cell2mat(NN(1,1)));
        str4=num2str(cell2mat(NN(1,2)));
        
        STRSTR=cat(2,'irfM(',str3,',1,',str1,',',str2,')',str4);
        if eval([STRSTR])
            vts=1;
        else
            vts=-1;
        end
        
        irfM(:,:,jj,ii)=irfM(:,:,jj,ii).*vts;
    end
end
Osign.irfM = irfM;
