%% Task 2: network-wide effect sizes from the ORIGINAL ACHR matrices
% Required workspace objects:
%   IL4ModelSampling, IL4samples, KO_IL4ModelSampling, KO_IL4samples
% Do not use the row-averaged 1,000-column R exports or Scenario B matrices.
%
% Cliff's delta is WT vs KO: negative values mean KO sampled fluxes are higher.
% Exact, tie-aware pairwise comparison via an O(n log n) sort/scan routine.

wtIDs = string(IL4ModelSampling.rxns(:));
koIDs = string(KO_IL4ModelSampling.rxns(:));
assert(size(IL4samples,1) == numel(wtIDs), 'WT reaction alignment failed');
assert(size(KO_IL4samples,1) == numel(koIDs), 'KO reaction alignment failed');
assert(numel(unique(wtIDs)) == numel(wtIDs), 'Duplicate WT reaction IDs');
assert(numel(unique(koIDs)) == numel(koIDs), 'Duplicate KO reaction IDs');
assert(all(isfinite(IL4samples(:))) && all(isfinite(KO_IL4samples(:))), 'Nonfinite sample values');

rxAll = union(wtIDs, koIDs, 'stable');
[hasWT, ixWT] = ismember(rxAll, wtIDs);
[hasKO, ixKO] = ismember(rxAll, koIDs);
nR = numel(rxAll);

MeanWT = NaN(nR,1); MeanKO = NaN(nR,1);
MedianWT = NaN(nR,1); MedianKO = NaN(nR,1);
CliffsDelta_WT_vs_KO = NaN(nR,1);
ReactionName = strings(nR,1); Subsystem = strings(nR,1);

for i = 1:nR
    if hasWT(i)
        x = double(IL4samples(ixWT(i),:));
        MeanWT(i) = mean(x); MedianWT(i) = median(x);
        mdl = IL4ModelSampling; idx = ixWT(i);
    else
        mdl = KO_IL4ModelSampling; idx = ixKO(i);
    end
    if hasKO(i)
        y = double(KO_IL4samples(ixKO(i),:));
        MeanKO(i) = mean(y); MedianKO(i) = median(y);
    end
    ReactionName(i) = model_annotation(mdl, 'rxnNames', idx);
    Subsystem(i) = model_annotation(mdl, 'subSystems', idx);
    if hasWT(i) && hasKO(i)
        CliffsDelta_WT_vs_KO(i) = cliffs_delta_sorted(x, y);
    end
end

DeltaFlux_KO_minus_WT = MeanKO - MeanWT;
AbsoluteFluxChange = abs(DeltaFlux_KO_minus_WT);
AbsCliffsDelta = abs(CliffsDelta_WT_vs_KO);
FluxMagnitudeDifference = abs(MeanKO) - abs(MeanWT);
PercentChange_PositiveFlux = NaN(nR,1);
validPercent = hasWT & hasKO & MeanWT > 1e-8 & MeanKO >= 0;
PercentChange_PositiveFlux(validPercent) = ...
    100 * (MeanKO(validPercent) - MeanWT(validPercent)) ./ MeanWT(validPercent);

% Flags annotate the results; they do not delete data from the complete table.
IsTransport = contains(lower(Subsystem), 'transport') | ...
              contains(lower(Subsystem), 'shuttle') | ...
              contains(lower(ReactionName), 'transport');
ExtremeReversal = (MeanWT .* MeanKO < 0) & ...
                  (abs(MeanWT) >= 500) & (abs(MeanKO) >= 500);
SaturatedDelta = AbsCliffsDelta >= 0.999999;
LowMeanFlux = hasWT & hasKO & ...
              (abs(MeanWT) < 1e-4) & (abs(MeanKO) < 1e-4);

T = table(rxAll, hasWT, hasKO, ReactionName, Subsystem, ...
    MeanWT, MeanKO, MedianWT, MedianKO, ...
    DeltaFlux_KO_minus_WT, AbsoluteFluxChange, FluxMagnitudeDifference, ...
    PercentChange_PositiveFlux, CliffsDelta_WT_vs_KO, AbsCliffsDelta, ...
    IsTransport, ExtremeReversal, SaturatedDelta, LowMeanFlux, ...
    'VariableNames', {'ReactionID','PresentWT','PresentKO','ReactionName','Subsystem', ...
    'MeanWT','MeanKO','MedianWT','MedianKO','DeltaFlux_KO_minus_WT', ...
    'AbsoluteFluxChange','FluxMagnitudeDifference','PercentChange_PositiveFlux', ...
    'CliffsDelta_WT_vs_KO','AbsCliffsDelta','IsTransport', ...
    'ExtremeReversal','SaturatedDelta','LowMeanFlux'});

% Full union of reactions: an absent ID is flagged, not silently imputed as 0.
writetable(T, 'Task2_ACHR_AllReactions_WithCoverage.csv');

% Genuine effect-size ranking for reactions sampled in BOTH conditions.
shared = T(T.PresentWT & T.PresentKO, :);
shared = sortrows(shared, {'AbsCliffsDelta','AbsoluteFluxChange','ReactionID'}, ...
                    {'descend','descend','ascend'});
shared.Rank = (1:height(shared)).';
writetable(shared, 'Task2_ACHR_Shared_Reaction_Ranking.csv');

highlightRxns = ["MAR04474";"MAR03931";"MAR04002";"MAR04040";"MAR04046";"MAR04036"];
highlights = shared(ismember(shared.ReactionID,highlightRxns),:);
writetable(highlights, 'Task2_ACHR_Six_Reactions.csv');

fprintf('WT reactions: %d; KO reactions: %d; union: %d; shared: %d\n', ...
        numel(wtIDs), numel(koIDs), nR, height(shared));
fprintf('Shared reactions at absolute Cliff delta = 1: %d\n', sum(shared.SaturatedDelta));
disp(highlights(:,{'ReactionID','MeanWT','MeanKO','PercentChange_PositiveFlux', ...
                   'CliffsDelta_WT_vs_KO','Rank'}));

%% Publication-facing filtered reaction ranking
filtered = shared(~shared.IsTransport & ~shared.ExtremeReversal & ...
                  ~shared.LowMeanFlux,:);
filtered = removevars(filtered, {'IsTransport','PresentWT','PresentKO', ...
    'ExtremeReversal','SaturatedDelta','LowMeanFlux','MedianWT','MedianKO'});
writetable(filtered,'Task2_ACHR_Shared_Reaction_Ranking_Filtered.csv');

%% Local helper functions
function d = cliffs_delta_sorted(x,y)
    x = sort(x(:)); y = sort(y(:));
    nx = numel(x); ny = numel(y);
    i = 1; j = 1; wins = 0; ties = 0;
    while i <= nx
        value = x(i);
        i2 = i;
        while i2 <= nx && x(i2) == value
            i2 = i2 + 1;
        end
        while j <= ny && y(j) < value
            j = j + 1;
        end
        k = j;
        while k <= ny && y(k) == value
            k = k + 1;
        end
        nxThisValue = i2 - i;
        wins = wins + nxThisValue * (j - 1);
        ties = ties + nxThisValue * (k - j);
        i = i2;
    end
    d = (2 * wins + ties - nx * ny) / (nx * ny);
end

function label = model_annotation(mdl, field, idx)
    label = "";
    if ~isfield(mdl, field)
        return
    end
    a = mdl.(field);
    if numel(a) < idx
        return
    end
    if iscell(a)
        raw = a{idx};
    else
        raw = a(idx);
    end
    try
        if iscell(raw)
            raw = string(raw);
            raw = raw(strlength(raw) > 0);
            label = strjoin(raw, '; ');
        else
            label = string(raw);
        end
    catch
        label = "";
    end
end
