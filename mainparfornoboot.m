close all
clear
clc
% load(['dataYieldsSept2020Full.mat']);
load(['dataILS_all_bruno.mat']);

countries = fieldnames(data);
clear data

countriesSelected = [1];

estOptions.wantBootstrap = 0;
for job = 81:81
    estOptions.end = 81 - job; 
    estOptions.figures = 0;
    estOptions.IRFVD = 0;
    estOptions.cutoff = 36; 
    for lags = [12]
        for pc_type =  [0]
            for block_size = [0]
                estOptions.lags = lags;
                estOptions.pc_type = pc_type;
                estOptions.user_block_size = block_size;
                for c =  1:size(countriesSelected,2)% 1:size(countries,1)
                    cc =  countriesSelected(c);
                    parforestimationOil3Latentnoboot(countries{cc,1},estOptions)
                end
            end
        end
    end
end