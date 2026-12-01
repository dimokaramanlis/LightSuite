function resout = reorganizeAreas(counts, signals, volumes, parcelinfo, aggtype)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
% count and volume correspond to half a hemisphere
%--------------------------------------------------------------------------
[Ngroups, ~, Nmice] = size(counts);
% smat    = atlasTreeToMat(st);
% smat    = smat(1:Ngroups, :);
[agglist, aggnames, parcelout] = getAggList(parcelinfo, aggtype);
[agglistcoarse, coarsenames]   = getAggList(parcelinfo, 'division');

indsout = parcelout.parcellation_index;
%--------------------------------------------------------------------------
% we first organize areas in a reasonable depth

cout       = nan(numel(aggnames), Nmice);
sigout     = nan(numel(aggnames), Nmice);
covout     = nan(numel(aggnames), Nmice);
volout     = nan(numel(aggnames), 1);
nameout    = cell(numel(aggnames), 3);
for ii = 1:numel(aggnames)
    row  = find(agglist== ii);
    % counts are averaged in hemispheres
    countsignal = squeeze(mean(counts(row, :, :), 2, 'omitmissing'));
    countsignal = reshape(countsignal, numel(row), Nmice);

    % volumes are the whole volme
    volssel         = volumes(row);
    volout(ii, :)   = sum(volssel, 1, 'omitmissing')/2;

    % fraction of the area volume with valid counts in each sample. leaves
    % without counts (nan) are not zeros: the count of the covered part is
    % scaled to the whole area volume, so that counts./volumes is the density
    % of the covered part, and areas without any coverage are nan
    isvalid  = ~isnan(countsignal);
    if sum(volssel, 'omitmissing') > 0
        covcurr = sum(volssel.*isvalid, 1, 'omitmissing')/sum(volssel, 'omitmissing');
    else
        covcurr = mean(isvalid, 1);
    end
    covout(ii, :)        = covcurr;
    cout(ii, :)          = sum(countsignal, 1, 'omitmissing')./covcurr;
    cout(ii, covcurr==0) = nan;

    % signal is averaged based on volume area
    wtscurr      = volssel/sum(volssel);
    bkgsignal    = squeeze(mean(signals(row, :, :), 2, 'omitmissing'));
    bkgsignal    = reshape(bkgsignal, numel(row), Nmice);
    % signaluse    = sum(wtscurr.*bkgsignal, 1, 'omitmissing');
    signaluse    = mean(bkgsignal, 1, 'omitmissing', 'Weights', wtscurr);
    sigout(ii,:) = signaluse;


    lastname = coarsenames(agglistcoarse(row));
    nameout(ii, :) = {parcelout.parcellation_term_name{ii}, ...
        parcelout.parcellation_term_acronym{ii}, lastname{1}};

end

%--------------------------------------------------------------------------
% we then get rid of things 
% 
% 1. without volume in the atlas
% 2. Hindbrain, Cerebellum, Olfactory bulb, fiber tracts

iclassrem = contains(lower(nameout(:,3)), 'nerves') |...
    contains(lower(nameout(:,3)), 'tracts') |...
    contains(lower(nameout(:,3)), 'system') | ...
    contains(lower(nameout(:,3)), 'unassigned') | ...
    contains(lower(nameout(:,3)), 'white matter') | ...
    contains(lower(nameout(:,3)), 'canal') | ...
    contains(lower(nameout(:,3)), 'aqueduct') | ...
    contains(lower(nameout(:,3)), 'ventricle');

% ikeeptype   = ~any(ismember(smat, st.id(find(iclassrem))), 2);
% ikeepvolume = volout > 1e-5;

ikeep   = ~iclassrem; % & ikeeptype;
resout.counts   = cout(ikeep,  :);
resout.volumes  = volout(ikeep, :);
resout.coverage = covout(ikeep, :); % covered fraction of the volume, counts.*coverage are the raw counts
resout.signal   = sigout(ikeep, :);
resout.names    = nameout(ikeep, :);
resout.indices  = indsout(ikeep, :);
% smatnew    = smat(ikeep, :);
colsall = [parcelout.red parcelout.green parcelout.blue]/255;
resout.cols     = colsall(ikeep, :);
%--------------------------------------------------------------------------

end
    
function [aggList, aggNames, parcelout] = getAggList(parcelinfo, aggType)

ichoose       = strcmp(parcelinfo.parcellation_term_set_name, aggType);
reducedparcel = parcelinfo(ichoose, :);
reducedparcel = sortrows(reducedparcel, "parcellation_index", 'ascend');

[aggNames, ia, aggList] = unique(reducedparcel.parcellation_term_name);
parcelout = reducedparcel(ia,:);
end