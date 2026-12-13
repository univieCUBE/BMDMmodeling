%% Task 3: GND fixed to original WT mean; reduced KO / RAVEN warmup / COBRA ACHR
% Inputs: IL4_KO_Model, IL4ModelSampling, IL4samples,
%         KO_IL4ModelSampling, KO_IL4samples
rng(123,'twister');
GND = 'MAR04474';
wtIDs = string(IL4ModelSampling.rxns);
iGND = find(wtIDs == GND,1);
GND_WT = mean(IL4samples(iGND,:));
modelFull = changeRxnBounds(IL4_KO_Model,GND,GND_WT,'b');
sol = optimizeCbModel(modelFull);
assert(sol.stat == 1);

% COBRA reduceModel workaround for reaction IDs with suffix '_r'.
modelFull.rxns = cellstr(regexprep(string(modelFull.rxns),'_r$','_bladibla'));
modelRed = reduceModel(modelFull);
modelRed.rxns = cellstr(regexprep(string(modelRed.rxns),'_bladibla$','_r'));

% RAVEN3 sampleWarmupPoints returns warmups x reactions.
warmupRed = sampleWarmupPoints(modelRed,'runParallel',false);
warmupCOBRA = warmupRed.';
save('Task3_Hybrid_COBRA_Warmup.mat','modelRed','warmupRed', ...
     'warmupCOBRA','GND_WT','-v7.3');

% COBRA ACHR, original settings: 10 files x 1000 points, thinning 200.
ACHRSampler(modelRed,warmupCOBRA,'Task3_Hybrid_OriginalSettings', ...
            10,1000,200,[],[],36000,1);
hybridSamples = loadSamples('Task3_Hybrid_OriginalSettings',10,250,2);
hybridSamples = hybridSamples(:,round(linspace(1,size(hybridSamples,2),2000)));
[modelHybrid,hybridSamples] = convRevSamples(modelRed,hybridSamples);
save('Task3_Hybrid_OriginalSettings_Final.mat','modelHybrid', ...
     'hybridSamples','GND_WT','-v7.3');

% Validation and comparison table.
b = zeros(size(modelHybrid.S,1),1);
if isfield(modelHybrid,'b') && ~isempty(modelHybrid.b), b=modelHybrid.b(:); end
maxResidual = max(abs(modelHybrid.S*hybridSamples-b),[],'all');
maxBoundViolation = max([0; modelHybrid.lb(:)-min(hybridSamples,[],2); ...
                       max(hybridSamples,[],2)-modelHybrid.ub(:)]);
fprintf('GND constrained KO: %d rxns, %d mets, %d samples\n', ...
    numel(modelHybrid.rxns),numel(modelHybrid.mets),size(hybridSamples,2));
fprintf('Max |Sv-b| %.8e; max bound violation %.8e\n', ...
    maxResidual,maxBoundViolation);

rxns = ["MAR04474";"MAR04002";"MAR04040";"MAR04036";"MAR04046"];
names = ["GND";"Adenylate kinase";"IMP dehydrogenase"; ...
         "OMP decarboxylase";"GMP synthetase"];
idsWT = string(IL4ModelSampling.rxns);
idsKO = string(KO_IL4ModelSampling.rxns);
idsClamp = string(modelHybrid.rxns);
[hasWT,iWT] = ismember(rxns,idsWT);
[hasKO,iKO] = ismember(rxns,idsKO);
[hasClamp,iClamp] = ismember(rxns,idsClamp);
assert(all(hasWT & hasKO & hasClamp));
MeanWT = mean(IL4samples(iWT,:),2);
MeanKO = mean(KO_IL4samples(iKO,:),2);
MeanClampedKO = mean(hybridSamples(iClamp,:),2);
AttenuationPct = 100*(MeanKO-MeanClampedKO)./(MeanKO-MeanWT);
summary = table(names,rxns,MeanWT,MeanKO,MeanClampedKO,AttenuationPct, ...
    'VariableNames',{'Reaction','ReactionID','MeanWT','MeanKO', ...
                     'MeanClampedKO','AttenuationPct'});
writetable(summary,'Task3_Nucleotide_SamplingMeans.csv');
