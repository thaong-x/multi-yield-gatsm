clear
close all
clc
cd ../
countries = {'US';'EA'};
graphTitles = {' 1-Year';'  1-Year in 1-Year';'  1-Year in 4-Year';'  5-Year in 5-Year'};

variables = {'lev','EC','TP';
    'Fw1y','Fw1yEC','Fw1yTP';
    'Fw1y','Fw1yEC','Fw1yTP';
    'Fw5y','Fw5yEC','Fw5yTP'};
maturities = [1;2;5;10];
horizons = [3 12 24];
jM = [1:numel(maturities)];
shockName = {'Level', 'Slope', 'Curvature','Oil supply','Economic act.','Consumption dem.','Inventory dem.'};

% modelName = '/estimationLenzaPrimiceriStrictPriors';
modelName = '/estimationLenzaPrimiceriStrictPriorsErrorInventory';

% modelName = '/estimationLenzaPrimiceri';
directoryFigures = [pwd,'/figures/',modelName,'/'];
mkdir(directoryFigures)

Shocks{4} =  'Oil supply';
Shocks{5} =  'Economic act.';
Shocks{6} =  'Consumption dem.';
Shocks{7} =  'Inventory dem.';

graphsTitle{1} = 'HP_3M';
graphsTitle{2} = 'HP_12M';

ii = 0;
for v1 = 1:2
    ii = ii +1;
    %     options.fig.timeline
    load([pwd,modelName,'/',countries{v1},'.mat'])
    inAll{v1} = out;
end
% for jhz_rp = 1:2
ii = 1; 
jAx = 0;
figureName  = 'VarianceDecompositions';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
varTable = [];

for ccc = 1:2
    %% Variance decomposition
    % ii = ccc;
    jVarTable = [];
    for v1 = 1:size(variables,1)
        % for v2 = 1:size(variables,2)
            jAx = jAx+1;
            in = inAll{ccc};
            options = in.options; 
            jVarDecLev = in.analysis.varAnalysis.(variables{v1,1}).yieldsVarDecomp;
            jVarDecEC = in.analysis.varAnalysis.(variables{v1,2}).yieldsVarDecomp;
            jVarDecTP = in.analysis.varAnalysis.(variables{v1,3}).yieldsVarDecomp;
            jVarDecLev =  permute(jVarDecLev(maturities(v1),:,horizons),[3 2 1]);
            jVarDecEC =  permute(jVarDecEC(maturities(v1),:,horizons),[3 2 1]);
            jVarDecTP =  permute(jVarDecTP(maturities(v1),:,horizons),[3 2 1]);
            jVarDec(:,:,1) = jVarDecLev ;
            jVarDec(:,:,2) = jVarDecEC;
            jVarDec(:,:,3) = jVarDecTP;
            varBars = [];
            for j = 1:size(jVarDec,3)
                if j <size(jVarDec,3)
                    varBars = [varBars;jVarDec(:,:,j);zeros(1,size(jVarDec,2))] ;
                else
                    varBars = [varBars;jVarDec(:,:,j)] ;
                end
            end
            jVarTable = [jVarTable [varBars NaN(size(varBars,1),1)]];
            ax.(['nr',num2str(jAx)]) = subplot(size(countries,1),size(variables,1),ii);
            bar(ax.(['nr',num2str(jAx)]),varBars,'stacked')
            set( ax.(['nr',num2str(jAx)]),'FontSize',14,'XTick',[1 2 3 4 5 6 7 8 9 10 11],'XTickLabel',...
                {'3m','1y','2y','','3m','1y','2y','','3m','1y','2y'});
            ylim([0 1])
            ii = ii + 1;
            title([countries{ccc} graphTitles{v1,1} ],'FontWeight','bold','FontSize',20);
            set(ax.(['nr',num2str(jAx)]) ,'FontSize',14);
        % end
    end
    varTable = [varTable;[jVarTable; NaN(1,size(jVarTable,2))]];
    %             close all
end  
legend(ax.(['nr',num2str(jAx)]) ,shockName,'Position',[0.230155369811682 0.0337682473483947 0.5925 0.0366713681241185],'Orientation','horizontal','FontWeight','bold','FontSize',18)

hold off
saveas(figure2save,[directoryFigures,'/',figureName,'.jpg'])
saveas(figure2save,[directoryFigures,'/',figureName,'.fig'])
% tableVarianceDecomposition.(graphsTitle{jhz_rp}) = varTable;
% end
