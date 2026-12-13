%% ACHR sampling - steady state and NADPH accounting
% Inputs: IL4ModelSampling, IL4samples, KO_IL4ModelSampling, KO_IL4samples
models = {IL4ModelSampling, KO_IL4ModelSampling};
fluxes = {IL4samples, KO_IL4samples};
condition = ["WT"; "Cyp27a1_KO"];
nadphIDs = ["MAM02555c[c]","MAM02555m[m]","MAM02555n[n]", ...
            "MAM02555p[p]","MAM02555r[r]"];
compartments = ["Cytosol","Mitochondria","Nucleus","Peroxisome", ...
                "Endoplasmic reticulum"];

for k = 1:2
    M = models{k}; V = fluxes{k};
    assert(size(M.S,2) == size(V,1));
    b = zeros(size(M.S,1),1);
    if isfield(M,'b') && ~isempty(M.b), b = M.b(:); end
    residual = M.S*V - b;
    nRxns(k,1) = numel(M.rxns);
    nMets(k,1) = numel(M.mets);
    nSamples(k,1) = size(V,2);
    maxResidual(k,1) = max(abs(residual(:)));
end
S1 = table(condition,nRxns,nMets,nSamples,maxResidual, ...
    'VariableNames',{'Condition','Model_Rxns','Model_Mets', ...
                     'ACHR_Samples','Maximum_Absolute_Sv_minus_b_Residual'});
writetable(S1,'Supplementary_Table_S1_Stoichiometric_Consistency.csv');

production = zeros(5,2); consumption = zeros(5,2);
for k = 1:2
    M = models{k}; V = fluxes{k};
    for c = 1:5
        mi = find(strcmp(string(M.mets),nadphIDs(c)),1);
        if isempty(mi), continue; end
        contributions = full(M.S(mi,:)).' .* V;
        production(c,k) = mean(sum(max(contributions,0),1));
        consumption(c,k) = mean(sum(max(-contributions,0),1));
    end
end
S2 = table(compartments.',production(:,1),consumption(:,1), ...
    production(:,2),consumption(:,2), ...
    'VariableNames',{'Compartment','WT_Production','WT_Consumption', ...
                     'KO_Production','KO_Consumption'});
writetable(S2,'Supplementary_Table_S2_NADPH_Compartment_Balance.csv');

% Reaction-level, compartment-specific production and consumption.
rows = {};
for c = 1:5
    idx = cell(1,2);
    for k = 1:2
        M = models{k};
        mi = find(strcmp(string(M.mets),nadphIDs(c)),1);
        if isempty(mi), idx{k} = strings(0,1); continue; end
        j = find(M.S(mi,:) ~= 0);
        idx{k} = string(M.rxns(j));
    end
    ids = union(idx{1},idx{2},'stable');
    for ii = 1:numel(ids)
        id = ids(ii);
        prod = zeros(1,2); cons = zeros(1,2);
        coeff = nan(1,2); present = false(1,2);
        subsystem = ""; reactionName = "";
        for k = 1:2
            M = models{k}; V = fluxes{k};
            j = find(strcmp(string(M.rxns),id),1);
            mi = find(strcmp(string(M.mets),nadphIDs(c)),1);
            if isempty(j) || isempty(mi), continue; end
            coeff(k) = full(M.S(mi,j));
            if coeff(k) == 0, continue; end
            present(k) = true;
            x = coeff(k)*V(j,:);
            prod(k) = mean(max(x,0));
            cons(k) = mean(max(-x,0));
            if subsystem == "" && isfield(M,'subSystems')
                v = M.subSystems{j};
                if iscell(v), subsystem = strjoin(string(v),'; ');
                else, subsystem = string(v); end
            end
            if reactionName == "" && isfield(M,'rxnNames')
                reactionName = string(M.rxnNames{j});
            end
        end
        rows(end+1,:) = {compartments(c),nadphIDs(c),id,subsystem,reactionName, ...
            prod(2),prod(1),cons(2),cons(1), ...
            prod(2)-cons(2),prod(1)-cons(1), ...
            coeff(2),coeff(1),present(1),present(2)};
    end
end
T = cell2table(rows,'VariableNames',{'Compartment','NADPHMetabolite', ...
    'ReactionID','Subsystem','ReactionName','MeanProduction_KO', ...
    'MeanProduction_WT','MeanConsumption_KO','MeanConsumption_WT', ...
    'MeanNetContribution_KO','MeanNetContribution_WT', ...
    'NADPHCoefficient_KO','NADPHCoefficient_WT','WT_Present','KO_Present'});
writetable(T,'NADPH_ACHR_Reaction_Comparison.csv');
