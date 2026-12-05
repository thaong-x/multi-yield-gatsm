function [xOpt  enOpt stpMSt]= sa(fobj,x0,xLwB,xUpB,opt)
%% =================== Short Description =============================== %%
% This code minimizes the function 'fobj' by using an adjusted version of
% the algorithm developed by Siarry et Al. "Enhanced Simulated Annealing
% for Globally Minimizing Functions of Many Continuous Variables", ACM TMS
% vol. 23, No 2.

% fObj   :          objective function
% xDim   : (1,1)    no. of variables to be maximized
% xAct   : (xDim,1) starting values and afterwards actual values
% xLwB   : (xDim,1) lower bounds
% xUpB   : (xDim,1) upper bounds
% nTemp  : (1,1)    no. of iterations before reduction in parameter T (tpar)
% rfTemp : (1,1)    reduction factor for parameter T (temp)
% nStLn  : (1,1)    no. of iterations before step length (VM) is adjusted
% neps   : (1,1)    no. of final function values to decide upon termination
% errTl  : (1,1)    error tolerance for termination
% nMax   : (1,1)    maximum no. of function evaluations
% temp   : (1,1)    parameter T
% vm     : (xDim,1) step length for each variable
% cVec   : (xDim,1) vector that controls the step lenght adjustment

% --------------------- INPUT VARIABLES --------------------------------- %
% fobj  :   (1,1)     function to be minimized
% xDim  :   (1,1)     dimension of x
% x0    :   (xDim,1)  starting value of the minimization
% xLwB  :   (xDim,1)  lower bound
% xUpB  :   (xDim,1)  upper bound
% opt   :   structured inputs that can contain the following
%           elements:
%   nTemp1:   End of temperature stage parameters nTemp1 (default = 12)
%   nTemp2:   End of temperature stage parameters nTemp2 (default = 100)
%   epsRel:   Stopping tests parameter no. 1 (default = 1e-6)
%   epsAbs:   Stopping tests parameter no. 2 (default = 1e-8)
%   nMax  :   Stopping tests parameter no. 3; Maximum number of iteration
%             above below the bound yBound (default = 50000)
%   yBound:   Values of fobj discarted in the iterations (default = 1e+20)
%   xSubs :   Size of the subsets of x that has to be taken while
%             performing the minimization  (default = .1 * xDim)
%   probOk:   Initial acceptance probability for uphill moves (default =.5)
%   tempAdjMin:   Temperature adjustment rule parameters (default = .10)
%   tempAdjMax:   Temperature adjustment rule parameters (default = 0.90)
%   stepInit:   ones(xDim,1)
%   ratMax:   Step vector adjustment rule parameters (default = 0.2)
%   ratMin:   Step vector adjustment rule parameters (default = 0.05)
%   extStp:   Step vector adjustment rule parameters (default = 2)
%   shrStp:   Step vector adjustment rule parameters (default = 0.5)
%   xTransf : Trasformation of the x (0
%   dgYini:   Initial FOBJ variation average         (default = 1)

% -----------------------Algotrithm Description------------------- %



% -------- Temperature Adjustment ---------------- %
% Given:
% avgYSt :
% nmvSt  :
% Compute
% avgYSt = avgYSt/nmvSt
% rfTmp  = Max [Min [eLowst/avgYSt, rMxTmp], rMiTmp]
% temp   = rfTmp * temp

% ------- Step Vector Adjustment ----------------- %
% Given:
% mOkSt(k) : (k = 1:xDim)
% mTotSt(k): (k = 1:xDim)
% Compute rOk(k) = mOkSt(k)/mTotSt(k), k = 1,. . ., xDim
% If rOk(k) > ratMax), then
% stpMSt(k) = stpMSt(k) * extStp
% Else if (rOk(k) < ratMin), then
% stpMSt(k) = stpMSt(k) * shrStp
% Endif
% ----------------------------------------------- %

% =================== End Short Description ============================ %%

%% ================== Check the Inputs ================================= %%
def = struct('nTemp1',5,'nTemp2',15,'epsRel',1e-7,'epsAbs',1e-9,...
    'nMax', ceil(100*sqrt(numel(x0(opt.blocks)))),'yBound',1e+020,'xSubs', 5/10,'probOk',.7,'tempAdjMin',.175,...
    'tempAdjMax',.90,'saStep',.05,'ratMax',.2,...
    'ratMin',.05,'extStp', 1.5,'shrStp', .5, 'dgYini',1000,'roStep',1,...
    'zeroInd',sqrt(sqrt(eps)),'xTransf',1,'OptMeth',1,'PercDrawn',5/10,...
    'Indicators',NaN,'Plots',0,'BarsInd',[],'BarTitles',[],'BarXAxes',[],...
    'Model',1,'DistrInf',[],'ModelType','structmod', 'Dir','Partial','blocks',1:length(x0));
if nargin < 2
    disp('not enough inputs!!!!')
elseif nargin == 3, xLwB = -10e10*ones(numel(x0),1);xUpB = +10e10*ones(numel(x0),1); opt = def;
elseif nargin == 4,     opt = def;
elseif nargin == 5
    st = {'nTemp1','nTemp2','epsRel','epsAbs','nMax','yBound','xSubs',...
        'probOk','tempAdjMin','tempAdjMax','saStep','ratMax',...
        'ratMin','extStp','shrStp','dgYini','roStep','zeroInd',...
        'xTransf','OptMeth','PercDrawn','Indicators','Plots','BarsInd',...
        'BarTitles','BarXAxes','Model','DistrInf','ModelType','Dir','blocks'};
    for nm=1:length(st)
        if ~isfield(opt,st{nm}), opt.(st{nm}) = def.(st{nm}); end
    end
else
    disp('too many inputs arguments')
end
if (isempty(xUpB)) && (isempty(xLwB)),  opt.xTransf =0; xLwB = -10e10*ones(numel(x0(opt.blocks)),1);xUpB = +10e10*ones(numel(x0(opt.blocks)),1);  end
persistent res
xDim =length(x0(opt.blocks));
res.ModelType   = opt.ModelType;
res.Model       = opt.Model;
res.Dir         = opt.Dir;
res.Partial     = opt.Partial;
% jPriors = 1;
res.max = 1000;
res.j   = 0;
res.BestLnLik   = zeros(res.max,1);
res.BestX       = zeros(res.max,xDim);
% PriorsX         = zeros(100,xDim);
res.PriorsX     = zeros(0,xDim);
% opt.xTransf = 0;
if (opt.xTransf == 1)
    % --- Find the costants for the transfomation of the variables --- %%

    % Costrust an indicator for each transformation

    tr.xBoundDiff=  xUpB(opt.blocks) - xLwB(opt.blocks);
    tr.xLogis  =  1*((abs(tr.xBoundDiff)>=10)&(abs(tr.xBoundDiff)<100));
    tr.xLn     =  (1-tr.xLogis).*(abs(tr.xBoundDiff)>= 100);
    tr.xLin    =  1 - tr.xLogis - tr.xLn; 

    % ------ logistic transformation ------------- %
    % the transformation applied is the following
    % x = (-1 + 2./(1+exp(-x)))

    % ------ logaritmic transformation ----------- %
    % the transformation applied is the following
    % x = -1 + log(x - a + 1)/b;
    tr.bLn = log(abs(tr.xLn .* min((xUpB(opt.blocks)-xLwB(opt.blocks)+1).^(1/2),+1e+50) +...    % "b" of the transformed x
        (1-tr.xLn) .* ones(xDim,1) .* exp(1)));         % "b" of the non transformed x

    tr.aLn = tr.xLn .* max((xLwB(opt.blocks)-2),-1e+50) ...             % "a" of the transformed x
        + (1-tr.xLn) .* zeros(xDim,1);                  % "a" the non transformed x


    % ------ linear transformation --------------- %
    % the transformation applied is the following
    % x = a + b * x
    % where
    % a = (-1-min/max)/ (1-min/max)
    % b =  (1-a)/max

    tr.linMin = tr.xLin .* max(xLwB(opt.blocks),-1e+50) - (1-tr.xLin) .* ones(xDim,1); % this make sure that min/max = -1 for the non transfromed x s.t. a=0
    tr.linMax = tr.xLin .* min(xUpB(opt.blocks),+1e+50) + (1-tr.xLin) .* ones(xDim,1); % this make sure that min/max = -1 for the non transfromed x s.t. a=0
    tr.aLin   = tr.xLin .* (-1-tr.linMin ./ tr.linMax)...
        ./ (1-tr.linMin ./ tr.linMax);
    tr.bLin   = tr.xLin .* 2 ./ (-tr.linMin + tr.linMax) + ...
        (1-tr.xLin) .* ones(xDim,1);
    tr.aLin   = tr.xLin .* (-tr.linMin - tr.linMax)...
        .* tr.bLin/2;

    % -End find the costants for the transfomation of the variables --- %%
    %     opt.roStep = (xtransf(min(xUpB,+1e+50),tr) - xtransf(max(xLwB,-1e+50),tr));
    opt.roStep = min(10./(xUpB(opt.blocks)-xLwB(opt.blocks)),1);
end
xSubs = ceil(opt.xSubs*xDim);
tmpIni  =   -opt.dgYini./log(opt.probOk); % Initial temperature

%% Step 1: Initialization
LnPriors    = zeros(xDim,1);
xFull       = x0;   
lnPdf       = fobj(xFull);
eInit       = lnPdf;                       % initial value of fobj 

% eInit       = (lnPdf.lnPriors + lnPdf.lnLik);                       % initial value of fobj
% OptLnPriors = lnPdf.lnPriors;
if (numel(opt.saStep)==1)
    % The user provided just a guess value for all the parameters
    stpInit     = opt.saStep .* ones(xDim,1) .* opt.roStep/2;
else
    % The user provided parameter specific guess value
    stpInit     = opt.saStep;
end
nFobj       = 0;          % Initial number of FOBJ evaluations
xOpt        = x0(opt.blocks);
enOpt       = eInit;      % initial optimal point
xStart      = x0(opt.blocks);
oldRGY      = eInit;
temp        = tmpIni;          % temperature
stpMSt      = stpInit;        % step vector
mVOkSt      = 0;                  % initial number of accepted moves at current temperature stage
mOkSt       = zeros(xDim,1);         % Initial vector of numbers; of accepted moves (one number for each
% variable) at current temperature stage
nMvUSt      = 0;                % Initial number of accepted uphill moves at current temperature stage
nmvSt       = 0;                % Initial number of attempted moves at current temperature stage
mTotSt      = zeros(xDim,1);       %Initial vector of numbers of attempted moves (one number for each
% variable) at current temperature stage
eLowst      = eInit;            % Initial minimal FOBJ value at current temperature stage
avgYSt      = 0;                %Initial sum of successive FOBJ values at current temperature stage
sdgYUp      = 0;                %Initial sum of accepted uphill FOBJ variations at current temperature
condition1 = 1;
%  (nFobj <= opt.nMax * xDim)== 1 || (temp < TSTOP)== 1 || all(stpMSt <
%  opt.epsRel .* stpInit + opt.epsAbs)== 1
counter1 = 0;
counter2 = 0;
counter3 = 0;
% countIterFig = 1;
% iterplots([],[] ,{'Iteration','','',''},...
%     {'Best LnLik','Act LnPriors','Best MargLnLik','EER Penalty'},...
%     {'Best LnLik','Act LnPriors','Best MargLnLik','EER Penalty'},...
%     'Initial',4);
% pause(.00001) 

%% Step 2: Rn Space Partitioning
while condition1 == 1,
    counter1 = counter1 + 1;
    counter3 = counter3 + 1;
    condtion2 = 1;
    while condtion2 == 1,
        counter2 = counter2 + 1;
        in1 = 1:xDim;
        xSubs = ceil(opt.xSubs*numel(in1)); 
        subs = in1(randperm(numel(in1)));
        subs = sort(subs(1:xSubs))';
        lnPdfCon = 1; 
        countLnPdfCon = 0;
        while lnPdfCon
            xTry            =   xStart;
            one             =   ones(xDim,1);
            if (opt.xTransf == 1)
                xRand           =   rand(xDim,1); 
                signs           =   (randn(xDim,1));
                signs           =   signs./abs(signs);
                xTry            =   xtransf(xTry,tr); 
                xTryUn          =   xTry; 
                xTryUn(subs)    =   xTry(subs) + signs(subs).* xRand(subs).* (stpMSt(subs));
                lowcon          =   find(xTryUn < -1);
                highcon         =   find(xTryUn > +1);
                xTry = xTryUn;
                if ~isempty(lowcon)
                    xTry(lowcon)  =  max(xTry(lowcon) + 2*signs(lowcon).*xRand(lowcon) .* stpMSt(lowcon),-1+exp(-35));
                end
                if ~isempty(highcon)
                    xTry(highcon) =  min(xTry(highcon) - 2*signs(highcon).*xRand(highcon) .* stpMSt(highcon),1-exp(-35));
                end 
                xTry = xinvtransf(xTry,tr);
                xTry = max(xTry,xLwB(opt.blocks)); 
                xTry = min(xTry,xUpB(opt.blocks)); 
            else
                xRand         =   randn(xDim,1);
                %             xTry(subs)    =   xTry(subs) + xRand(subs).* (stpMSt(subs)).* max(xOpt(subs),1e-2);
                xTry(subs)    =   xTry(subs) + xRand(subs).* (stpMSt(subs));
                lowcon          =   (xTry<xLwB);
                highcon         =   (xTry>xUpB);
                if sum(lowcon)>0
                    xTry(lowcon>0)  =  xTry(lowcon>0) - 2*xRand(lowcon>0) .* stpMSt(lowcon>0);
                end
                if sum(highcon)>0
                    xTry(highcon>0) =  xTry(highcon>0) - 2*xRand(highcon>0) .* stpMSt(highcon>0);
                end
            end   
            xFull(opt.blocks)  = xTry; 
            %         tic 
            
            lnPdf       =  fobj(xFull);     
            if lnPdf < -10e10
                disp('Likelihood too high')
            end
            lnPdfCon = ((lnPdf >1.000000000000000e+10)&&(countLnPdfCon<2));
            countLnPdfCon = countLnPdfCon+1; 
        end  
        
        %         toc
%         rNewGY      =  lnPdf.lnPriors + lnPdf.lnLik;
        rNewGY      =  lnPdf; 
        deltaE      =  rNewGY - oldRGY;
        if (rNewGY < opt.yBound)
            mTotSt(subs)=   mTotSt(subs)+ one(subs);
            nmvSt       =   nmvSt+1;
            nFobj       =   nFobj+1;
            avgYSt      =   avgYSt + rNewGY;
            [xStart oldRGY enOpt xOpt eLowst mOkSt mVOkSt nMvUSt sdgYUp]= ...
                f(deltaE,subs,rNewGY,xStart,xTry,oldRGY,enOpt,xOpt,eLowst...
                ,temp, mOkSt,mVOkSt,nMvUSt,sdgYUp);
        else
            nmvSt       =   nmvSt+1;
            nFobj       =   nFobj+1;            
        end
        %         Step 4 Acceptance or Rejection of that Movement
        cond1 = (nFobj > opt.nMax);
%         cond4 = (mVOkSt < min(opt.nTemp1 * xDim,10));
%         cond5 = (nmvSt < min(opt.nTemp2 * xDim,10));
        cond4 = (mVOkSt < ceil(opt.nTemp1 * xDim));
        cond5 = (nmvSt < ceil(opt.nTemp2 * xDim));
        condtion2 =(cond4==1 && cond5==1 && cond1==0);  
    end %% Step 5: Test for End of Temperature Stage
    if opt.display
        disp('End of temperature stage')
        sadisplay(nFobj,enOpt)
        format long
    end
    %% Step 6: Temperature Adjustment
    avgYSt      =   avgYSt/nmvSt; 
    rfTmp       =   max(min(eLowst/avgYSt, opt.tempAdjMax), opt.tempAdjMin);
    temp        =   rfTmp * temp;
    P_stop      =   opt.epsRel * opt.probOk + opt.epsAbs;
    df_stop     =   opt.epsRel .* opt.dgYini + opt.epsAbs;
    TSTOP       =   -df_stop/log(P_stop);
    %% Step 7: Step Vector Adjustment
    rOk         =   mOkSt ./ max(mTotSt,1);
    INDEX1      =   (rOk > opt.ratMax); 
    INDEX2      =   (rOk < opt.ratMin);
    stpMSt      =   (~INDEX2).*(~INDEX1) .* stpMSt +... % Values of stpMSt that do not change
        INDEX1 .* stpMSt .* opt.extStp +...             % Values of rOk violating the Upper bound
        INDEX2 .* stpMSt .* opt.shrStp;                 % Values of rOk violating the Lower bound
    stpMSt      = max(stpMSt,0.000000001); 
    %     stpMSt
    %% Begin a new temperature stage
    res.stpMSt = stpMSt;
    mVOkSt  = 0;
    nMvUSt  = 0;
    nmvSt   = 0;
    mOkSt   = zeros(xDim,1);
    mTotSt  = zeros(xDim,1);
    eLowst  = oldRGY;       % (FOBJ value of the last accepted point)
    % eLowst  = enOpt;
    averageF =avgYSt;
    avgYSt  = 0;
    sdgYUp  = 0;
    cond1 = (nFobj > opt.nMax);
    cond2 = 0;%(temp < 0.05*TSTOP);
    cond3 = 0;%any(stpMSt < opt.epsRel .* stpInit + opt.epsAbs);
    enOptPrev(:,counter1) = enOpt;
    cond0 = 0;
    if counter3 > 5
        if enOpt==enOptPrev(:,counter1-4)
            xStart  = xOpt;
            counter3 = 0;
            cond0 = 1;
            if opt.display
                disp('early exit: no change in the likelihood')
            end
        elseif abs(abs(enOpt-enOptPrev(:,counter1-2))/abs(enOptPrev(:,counter1-2)))<1e-8
            xStart  = xOpt;
            counter3 = 0;
            cond0 = 1;
            if opt.display
                disp('early exit: changes in the likelihood too small')
            end
        end

        %             if counter1 > 20,
        %                 cond0 =(enOpt==enOptPrev(:,counter1-20));
        %             end
    end
    condition1 = (cond0==0&&cond1==0&&cond2==0&&cond3==0);
end



%% Extra Functions

    function y = xtransf(x,str)
%         yLogis = (-1 + 2./(1+exp(-x.* str.xLogis)));
%         yLn    = (-1 + log(x .* str.xLn - str.aLn - 1) ./ str.bLn);
%         yLin   = str.aLin + str.bLin .* x .* str.xLin;
%         y = yLogis.* str.xLogis + yLn.* str.xLn + yLin.* str.xLin;
%                 yLogis = (-1 + 2./(1+exp(-x.* str.xLogis)));
%         yLn    = (-1 + log(x .* str.xLn - str.aLn - 1) ./ str.bLn);
%         yLin   = str.aLin + str.bLin .* x .* str.xLin;
        y(str.xLogis>0,1) = (-1 + 2./(1+exp(-x(str.xLogis>0))));
        y(str.xLin>0,1) = str.aLin(str.xLin>0) + str.bLin(str.xLin>0) .* x(str.xLin>0);
        y(str.xLn>0,1) = (-1 + log(x(str.xLn>0) - str.aLn(str.xLn>0) - 1) ./ str.bLn(str.xLn>0));
    end
    function y = xinvtransf(x,str)
%         yLogis  = -log(2 ./(x .* str.xLogis + 1) - 1);
%         yLn     = (exp((x.* str.xLn + 1) .* str.bLn) + str.aLn + 1);
%         yLin    = (x .* str.xLin - str.aLin) ./ str.bLin;
%         y = yLogis.* str.xLogis + yLn.* str.xLn + yLin.* str.xLin;
        
%         yLogis  = -log(2 ./(x .* str.xLogis + 1) - 1);
%         yLn     = (exp((x.* str.xLn + 1) .* str.bLn) + str.aLn + 1);
%         yLin    = (x .* str.xLin - str.aLin) ./ str.bLin;
        y(str.xLogis>0,1)   =  -log(2 ./(x(str.xLogis>0,1)+ 1) - 1);
        y(str.xLn>0,1)     =  (exp((x(str.xLn>0,1) + 1) .* str.bLn(str.xLn>0,1)) + str.aLn(str.xLn>0,1) + 1);
        y(str.xLin>0,1)      =  (x (str.xLin>0,1) - str.aLin(str.xLin>0,1)) ./ str.bLin(str.xLin>0,1);
        
    end

    function [xSt yOld yOpt xOpt yLwt m mv nmv yUp]= f(d,subs,y,xSt,x,yOld,yOpt,xOpt,yLwt...
            ,t, m,mv,nmv,yUp)
        if d <=0
            xSt  = x;
            yOld = y;
            if y < yOpt,
                yOpt                = y;
                xOpt                = x;
            end
            if y < yLwt
                yLwt = y;
            end
            m(subs) =   m(subs) + 1;
            mv      =   mv + 1;
            nmv     =   nmv + 1;
        else
            ACCEPT  =  (exp(-d/t)>=rand);
            xSt     =   ACCEPT * x + (1-ACCEPT) * xSt;
            yOld    =   ACCEPT * y + (1-ACCEPT) * yOld;
            m(subs) =   m(subs) + ACCEPT*one(subs);
            mv      =   mv + ACCEPT;
            nmv     =   nmv + ACCEPT;
            yUp     =   yUp + d;
        end
    end
end
