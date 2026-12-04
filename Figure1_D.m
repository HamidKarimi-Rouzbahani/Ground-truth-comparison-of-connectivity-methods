clc;
clear;
close all;

%% ================== Configuration ==================

dataFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Connectivity';

preFile = fullfile( ...
    dataFolder, ...
    'HUP088_Conn_Pre.mat');

postFile = fullfile( ...
    dataFolder, ...
    'HUP088_Conn_Post.mat');

% Condition displayed in the illustrative feature matrix:
% 'Pre-Ictal', 'Ictal', or 'Difference'
conditionToDisplay = 'Ictal';

% Display the 30 features of one representative channel
displayChannel = 1;

bandNames = { ...
    'Delta', ...
    'Theta', ...
    'Alpha', ...
    'Beta', ...
    'Gamma', ...
    'Broad'};

featureNames = { ...
    'IS', ...
    'OS', ...
    'CC', ...
    'ECC', ...
    'BC'};

nBands    = numel(bandNames);
nFeatures = numel(featureNames);

%% ================== Check input files ==================

if ~isfile(preFile)
    error('File not found:\n%s',preFile);
end

if ~isfile(postFile)
    error('File not found:\n%s',postFile);
end

%% ================== Load connectivity data ==================

PreData  = load(preFile);
PostData = load(postFile);

if ~isfield(PreData,'Conn_Pre')
    error('Conn_Pre was not found in:\n%s',preFile);
end

if ~isfield(PostData,'Conn_Post')
    error('Conn_Post was not found in:\n%s',postFile);
end

if ~isfield(PreData.Conn_Pre,'LMFIT')
    error('Conn_Pre.LMFIT was not found.');
end

if ~isfield(PostData.Conn_Post,'LMFIT')
    error('Conn_Post.LMFIT was not found.');
end

ConnPre  = double(PreData.Conn_Pre.LMFIT);
ConnPost = double(PostData.Conn_Post.LMFIT);

%% ================== Validate dimensions ==================

if ~isequal(size(ConnPre),size(ConnPost))
    error(['Conn_Pre.LMFIT and Conn_Post.LMFIT ', ...
           'must have the same dimensions.']);
end

nChannels = size(ConnPre,1);
nColumns  = size(ConnPre,2);
nFrames   = size(ConnPre,3);

if nChannels ~= nColumns
    error('Each connectivity matrix must be square.');
end

if mod(nFrames,nBands) ~= 0
    error('The third dimension must be divisible by 6.');
end

if displayChannel < 1 || displayChannel > nChannels
    error( ...
        'displayChannel must be between 1 and %d.', ...
        nChannels);
end

%% ================== Average each frequency band ==================
% Third-dimension order:
%
% Delta, Theta, Alpha, Beta, Gamma, Broad,
% Delta, Theta, Alpha, Beta, Gamma, Broad, ...

PreBand  = nan(nChannels,nChannels,nBands);
PostBand = nan(nChannels,nChannels,nBands);

for b = 1:nBands

    frameIndices = b:nBands:nFrames;

    PreBand(:,:,b) = mean( ...
        ConnPre(:,:,frameIndices), ...
        3, ...
        'omitnan');

    PostBand(:,:,b) = mean( ...
        ConnPost(:,:,frameIndices), ...
        3, ...
        'omitnan');
end

%% ================== Select displayed condition ==================

switch lower(strtrim(conditionToDisplay))

    case {'pre','pre-ictal','preictal'}

        SelectedConnectivity = PreBand;
        conditionName = 'Pre-Ictal';

    case {'post','ictal','post-ictal'}

        SelectedConnectivity = PostBand;
        conditionName = 'Ictal';

    case {'difference','diff','post-pre','ictal-pre'}

        SelectedConnectivity = PostBand - PreBand;
        conditionName = 'Difference';

    otherwise

        error(['conditionToDisplay must be ', ...
               '''Pre-Ictal'', ''Ictal'', or ''Difference''.']);
end

%% ================== Calculate 30 graph features ==================
% FeatureMatrix dimensions:
%
% 5 graph features x 6 frequency bands
%
% Rows:
% 1 = IS
% 2 = OS
% 3 = CC
% 4 = ECC
% 5 = BC

FeatureMatrix = nan(nFeatures,nBands);

for b = 1:nBands

    connectivityMatrix = SelectedConnectivity(:,:,b);

    % Replace non-finite values
    connectivityMatrix(~isfinite(connectivityMatrix)) = 0;

    % Self-connections are not included
    connectivityMatrix(1:nChannels+1:end) = 0;

    %% ---------- Connectivity normalisation ----------

    connectivityMatrix = ...
        weight_conversion(connectivityMatrix,'normalize');

    connectivityMatrix(~isfinite(connectivityMatrix)) = 0;

    %% ---------- In-strength and out-strength ----------

    [inStrength,outStrength,~] = ...
        strengths_dir(connectivityMatrix);

    inStrength  = inStrength(:);
    outStrength = outStrength(:);

    % Use the same combined normalisation as the original code
    combinedStrength = [ ...
        inStrength;
        outStrength];

    strengthMaximum = max(combinedStrength);

    if isempty(strengthMaximum) || ...
            ~isfinite(strengthMaximum) || ...
            strengthMaximum == 0

        combinedStrength = zeros(size(combinedStrength));

    else

        combinedStrength = ...
            combinedStrength ./ strengthMaximum;
    end

    inStrength = ...
        combinedStrength(1:nChannels);

    outStrength = ...
        combinedStrength(nChannels+1:end);

    %% ---------- Clustering coefficient ----------

    clusteringCoefficient = ...
        real(clustering_coef_wd(connectivityMatrix));

    clusteringCoefficient = ...
        clusteringCoefficient(:);

    clusteringCoefficient( ...
        ~isfinite(clusteringCoefficient)) = 0;

    clusteringMaximum = max(clusteringCoefficient);

    if isempty(clusteringMaximum) || ...
            ~isfinite(clusteringMaximum) || ...
            clusteringMaximum == 0

        clusteringCoefficient = ...
            zeros(size(clusteringCoefficient));

    else

        clusteringCoefficient = ...
            clusteringCoefficient ./ clusteringMaximum;
    end

    %% ---------- Eccentricity ----------

    [~,~,eccentricity,~,~] = ...
        charpath(connectivityMatrix);

    eccentricity = eccentricity(:);

    eccentricity(~isfinite(eccentricity)) = 0;

    eccentricityMaximum = max(eccentricity);

    if isempty(eccentricityMaximum) || ...
            ~isfinite(eccentricityMaximum) || ...
            eccentricityMaximum == 0

        eccentricity = zeros(size(eccentricity));

    else

        eccentricity = ...
            eccentricity ./ eccentricityMaximum;
    end

    %% ---------- Betweenness centrality ----------

    lengthMatrix = inf(size(connectivityMatrix));

    validConnections = ...
        isfinite(connectivityMatrix) & ...
        connectivityMatrix > 0;

    lengthMatrix(validConnections) = ...
        1 ./ connectivityMatrix(validConnections);

    lengthMatrix(1:nChannels+1:end) = 0;

    betweennessCentrality = ...
        betweenness_wei(lengthMatrix);

    betweennessCentrality = ...
        betweennessCentrality(:);

    betweennessCentrality( ...
        ~isfinite(betweennessCentrality)) = 0;

    betweennessMaximum = max(betweennessCentrality);

    if isempty(betweennessMaximum) || ...
            ~isfinite(betweennessMaximum) || ...
            betweennessMaximum == 0

        betweennessCentrality = ...
            zeros(size(betweennessCentrality));

    else

        betweennessCentrality = ...
            betweennessCentrality ./ betweennessMaximum;
    end

    %% ---------- Store the selected channel ----------

    FeatureMatrix(:,b) = [ ...
        inStrength(displayChannel);
        outStrength(displayChannel);
        clusteringCoefficient(displayChannel);
        eccentricity(displayChannel);
        betweennessCentrality(displayChannel)];
end

%% ================== Final cleanup ==================

FeatureMatrix(~isfinite(FeatureMatrix)) = 0;

% Keep values inside the normalised display range
FeatureMatrix = max(0,min(1,FeatureMatrix));

%% ================== Draw feature matrix ==================

figure( ...
    'Color','w', ...
    'Position',[200 100 900 620]);

ax = axes( ...
    'Position',[0.12 0.14 0.72 0.75]);

imagesc(ax,FeatureMatrix);

axis(ax,'image');

set(ax, ...
    'YDir','normal', ...
    'Color','w', ...
    'FontName','Arial', ...
    'FontSize',15, ...
    'FontWeight','bold', ...
    'LineWidth',1);

clim(ax,[0 1]);
colormap(ax,parula(256));

%% ================== Axis labels ==================

xticks(ax,1:nBands);
xticklabels(ax,bandNames);

yticks(ax,1:nFeatures);
yticklabels(ax,featureNames);

xlabel(ax,'');
ylabel(ax,'');

%% ================== White cell borders ==================

hold(ax,'on');

for x = 0.5:1:(nBands+0.5)

    plot(ax, ...
        [x x], ...
        [0.5 nFeatures+0.5], ...
        '-', ...
        'Color',[0.92 0.92 0.92], ...
        'LineWidth',1.4);
end

for y = 0.5:1:(nFeatures+0.5)

    plot(ax, ...
        [0.5 nBands+0.5], ...
        [y y], ...
        '-', ...
        'Color',[0.92 0.92 0.92], ...
        'LineWidth',1.4);
end

%% ================== Numerical values ==================
% All values are displayed using large black text.

for row = 1:nFeatures

    for column = 1:nBands

        text( ...
            ax, ...
            column, ...
            row, ...
            sprintf('%.2f',FeatureMatrix(row,column)), ...
            'Color','k', ...
            'FontName','Arial', ...
            'FontSize',14, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end
end

%% ================== Title ==================

title( ...
    ax, ...
    'Graph Theory Features', ...
    'FontName','Arial', ...
    'FontSize',19, ...
    'FontWeight','bold');

%% ================== Colour bar ==================

cb = colorbar(ax);

cb.FontName = 'Arial';
cb.FontSize = 13;
cb.FontWeight = 'bold';
cb.LineWidth = 1;

cb.Ticks = 0:0.1:1;
cb.Limits = [0 1];

hold(ax,'off');

%% ================== Command-window summary ==================

fprintf('\n========================================\n');
fprintf('Graph-theory feature matrix generated.\n');
fprintf('Condition: %s\n',conditionName);
fprintf('Displayed channel: %d\n',displayChannel);
fprintf('Matrix size: %d features x %d frequency bands\n', ...
    nFeatures,nBands);
fprintf('========================================\n');

disp(array2table( ...
    FeatureMatrix, ...
    'VariableNames',bandNames, ...
    'RowNames',featureNames));