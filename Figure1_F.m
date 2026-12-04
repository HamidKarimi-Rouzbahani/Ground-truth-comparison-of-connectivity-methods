clc;
clear;
close all;

%% ========================================================================
%% Configuration
%% ========================================================================

connectivityFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Connectivity';


selectedPatientID = 'HUP134';

postFile = fullfile( ...
    connectivityFolder, ...
    [selectedPatientID '_Conn_Post.mat']);

%% ========================================================================
%% User-adjustable settings
%% ========================================================================

% Display nodes whose net-flow magnitude reaches at least
% 30% of the largest net-flow magnitude.
nodeThreshold = 0.30;

% Display edges whose connectivity magnitude reaches at least
% 50% of the maximum connectivity magnitude.
edgeThreshold = 0.50;

% Always display at least this number of nodes.
minimumDisplayedNodes = 2;

% Node-size settings
minimumNodeSize = 7;
maximumAdditionalNodeSize = 13;

% Edge-width settings
minimumEdgeWidth = 0.8;
maximumAdditionalEdgeWidth = 4.2;

arrowSize = 10;
randomSeed = 42;

%% ========================================================================
%% Validate settings
%% ========================================================================

if nodeThreshold < 0 || nodeThreshold > 1
    error('nodeThreshold must be between 0 and 1.');
end

if edgeThreshold < 0 || edgeThreshold > 1
    error('edgeThreshold must be between 0 and 1.');
end

if minimumDisplayedNodes < 1 || ...
        minimumDisplayedNodes ~= round(minimumDisplayedNodes)

    error('minimumDisplayedNodes must be a positive integer.');
end

if ~isfile(postFile)
    error('File not found:\n%s',postFile);
end

%% ========================================================================
%% Load HUP134 Post-seizure connectivity
%% ========================================================================

PostData = load(postFile);

if ~isfield(PostData,'Conn_Post') || ...
        ~isfield(PostData.Conn_Post,'LMFIT')

    error('%s does not contain Conn_Post.LMFIT.',postFile);
end

if ~isfield(PostData,'label')
    error('%s does not contain label information.',postFile);
end

lab = PostData.label;

if ~isfield(lab,'SZ_idx') || ...
        ~isfield(lab,'NZ_idx')

    error('The label structure must contain SZ_idx and NZ_idx.');
end

Cpost = double(PostData.Conn_Post.LMFIT);

if ndims(Cpost) ~= 3 || ...
        size(Cpost,1) ~= size(Cpost,2)

    error('Conn_Post.LMFIT must be a square 3-D array.');
end

originalN = size(Cpost,1);

%% ========================================================================
%% Obtain SZ and NZ channel indices
%% ========================================================================

sz = unique(double(lab.SZ_idx(:)));
nz = unique(double(lab.NZ_idx(:)));

if isempty(sz)
    error('No SZ channels were found for HUP134.');
end

if isempty(nz)
    error('No NZ channels were found for HUP134.');
end

if any([sz; nz] < 1) || ...
        any([sz; nz] > originalN)

    error('SZ_idx or NZ_idx contains an invalid channel index.');
end

if ~isempty(intersect(sz,nz))
    error('SZ and NZ channel indices overlap.');
end

%% ========================================================================
%% Extract channel names
%% ========================================================================

channelNames = getChannelNames( ...
    PostData, ...
    lab, ...
    originalN);

%% ========================================================================
%% Select Broad/Whole-band connectivity
%% ========================================================================
% Connectivity order:
%
% Delta, Theta, Alpha, Beta, Gamma, Broad,
% Delta, Theta, Alpha, Beta, Gamma, Broad, ...
%
% Therefore, Broad-band matrices are:
% 6, 12, 18, 24, ...

numberOfBands = 6;

broadBandIndices = ...
    numberOfBands:numberOfBands:size(Cpost,3);

if isempty(broadBandIndices)
    error('No Broad-band matrices were found.');
end

%% ========================================================================
%% Average Post-seizure Broad-band connectivity
%% ========================================================================

MpostRaw = mean( ...
    Cpost(:,:,broadBandIndices), ...
    3, ...
    'omitnan');

MpostRaw(~isfinite(MpostRaw)) = 0;
MpostRaw(1:originalN+1:end) = 0;

%% ========================================================================
%% Retain explicitly labelled SZ and NZ channels
%% ========================================================================

keepChannels = sort(unique([sz; nz]));

MpostRaw = MpostRaw( ...
    keepChannels, ...
    keepChannels);

channelNames = channelNames(keepChannels);

% zone = 1: SZ
% zone = 0: NZ
zone = double(ismember(keepChannels,sz));

nChannels = numel(keepChannels);

MpostRaw(1:nChannels+1:end) = 0;

%% ========================================================================
%% Signed within-patient normalisation
%% ========================================================================
% The sign of every connection is retained.
% Absolute magnitude is used only to calculate the normalisation scale.

connectivityMagnitudes = abs(MpostRaw);

normalisationScale = max( ...
    connectivityMagnitudes, ...
    [], ...
    'all');

if isfinite(normalisationScale) && ...
        normalisationScale > 0

    Mpost = MpostRaw ./ normalisationScale;

else

    Mpost = zeros(size(MpostRaw));
end

Mpost(~isfinite(Mpost)) = 0;
Mpost(1:nChannels+1:end) = 0;

%% ========================================================================
%% Calculate signed directional net flow
%% ========================================================================
% Matrix direction:
% Mpost(i,j) = channel i -> channel j
%
% Positive PostFlow:
% outgoing connectivity > incoming connectivity
%
% Negative PostFlow:
% incoming connectivity > outgoing connectivity

outgoingStrength = sum(Mpost,2,'omitnan');
incomingStrength = sum(Mpost,1,'omitnan')';

postFlow = outgoingStrength - incomingStrength;

%% ========================================================================
%% Calculate normalised node importance
%% ========================================================================

postFlowMagnitude = abs(postFlow);

maximumFlowMagnitude = max(postFlowMagnitude);

if isfinite(maximumFlowMagnitude) && ...
        maximumFlowMagnitude > 0

    nodeImportance = ...
        postFlowMagnitude ./ maximumFlowMagnitude;

else

    nodeImportance = zeros(nChannels,1);
end

%% ========================================================================
%% Select displayed nodes
%% ========================================================================

if nodeThreshold > 0

    displayNodeMask = ...
        nodeImportance >= nodeThreshold;

else

    displayNodeMask = true(nChannels,1);
end

% Guarantee the minimum number of displayed nodes
numberToRetain = min( ...
    minimumDisplayedNodes, ...
    nChannels);

if sum(displayNodeMask) < numberToRetain

    [~,nodeOrder] = sort( ...
        nodeImportance, ...
        'descend');

    displayNodeMask( ...
        nodeOrder(1:numberToRetain)) = true;
end

%% ========================================================================
%% Apply edge threshold
%% ========================================================================

Mdisplay = Mpost;

if edgeThreshold > 0

    retainedEdgeMask = ...
        abs(Mdisplay) >= edgeThreshold;

    Mdisplay(~retainedEdgeMask) = 0;
end

Mdisplay(~isfinite(Mdisplay)) = 0;
Mdisplay(1:nChannels+1:end) = 0;

% Remove edges connected to hidden nodes
hiddenNodeMask = ~displayNodeMask;

Mdisplay(hiddenNodeMask,:) = 0;
Mdisplay(:,hiddenNodeMask) = 0;

%% ========================================================================
%% Retain displayed nodes for the network
%% ========================================================================

displayedIndices = find(displayNodeMask);

Mshown = Mdisplay( ...
    displayedIndices, ...
    displayedIndices);

namesShown = channelNames(displayedIndices);
zoneShown = zone(displayedIndices);

importanceShown = ...
    nodeImportance(displayedIndices);

%% ========================================================================
%% Create directed graph
%% ========================================================================

G = digraph( ...
    Mshown, ...
    namesShown);

%% ========================================================================
%% Draw the network
%% ========================================================================

figure( ...
    'Color','w', ...
    'Position',[150 80 1000 850]);

ax = axes( ...
    'Position',[0.05 0.05 0.90 0.88]);

hold(ax,'on');

rng(randomSeed);

networkPlot = plot( ...
    ax, ...
    G, ...
    'Layout','force', ...
    'Iterations',500, ...
    'NodeLabel',namesShown);

%% ========================================================================
%% Node colours
%% ========================================================================
% SZ nodes = red
% NZ nodes = blue

nzColour = [0.10 0.45 0.75];
szColour = [0.85 0.10 0.10];

nodeColours = repmat( ...
    nzColour, ...
    numel(zoneShown), ...
    1);

szMask = zoneShown == 1;

nodeColours(szMask,:) = repmat( ...
    szColour, ...
    sum(szMask), ...
    1);

networkPlot.NodeColor = nodeColours;

%% ========================================================================
%% Node sizes
%% ========================================================================

networkPlot.MarkerSize = ...
    minimumNodeSize + ...
    maximumAdditionalNodeSize .* importanceShown;

%% ========================================================================
%% Edge appearance
%% ========================================================================

if numedges(G) > 0

    edgeWeights = G.Edges.Weight;
    edgeMagnitudes = abs(edgeWeights);

    minimumMagnitude = min(edgeMagnitudes);
    maximumMagnitude = max(edgeMagnitudes);

    if maximumMagnitude > minimumMagnitude

        networkPlot.LineWidth = ...
            minimumEdgeWidth + ...
            maximumAdditionalEdgeWidth .* ...
            (edgeMagnitudes-minimumMagnitude) ./ ...
            (maximumMagnitude-minimumMagnitude);

    else

        networkPlot.LineWidth = repmat( ...
            minimumEdgeWidth + ...
            maximumAdditionalEdgeWidth/2, ...
            numedges(G), ...
            1);
    end

    % All directed edges are displayed in black
    networkPlot.EdgeColor = [0 0 0];
end

networkPlot.ArrowSize = arrowSize;
networkPlot.NodeFontSize = 10;
networkPlot.NodeFontWeight = 'bold';

%% ========================================================================
%% Title and final appearance
%% ========================================================================

title( ...
    ax, ...
    'Network Topology', ...
    'FontSize',18, ...
    'FontWeight','bold');

axis(ax,'off');
hold(ax,'off');

%% ========================================================================
%% Command-window summary
%% ========================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('Biomarker network generated for HUP134\n');
fprintf('============================================================\n');
fprintf('Frequency band: Broad\n');
fprintf('Displayed nodes: %d\n',numnodes(G));
fprintf('Displayed edges: %d\n',numedges(G));
fprintf('Node threshold: %.2f\n',nodeThreshold);
fprintf('Edge threshold: %.2f\n',edgeThreshold);
fprintf('============================================================\n');

%% ========================================================================
%% Local functions
%% ========================================================================

function names = getChannelNames(PostData,lab,N)
% Extract channel names from the loaded Post-seizure file.

    names = {};

    possibleFields = { ...
        'channel_names', ...
        'channelNames', ...
        'ChannelNames', ...
        'channels', ...
        'Channels', ...
        'labels', ...
        'Labels'};

    containers = {PostData,lab};

    for containerIndex = 1:numel(containers)

        currentContainer = ...
            containers{containerIndex};

        for fieldIndex = 1:numel(possibleFields)

            currentField = ...
                possibleFields{fieldIndex};

            if isstruct(currentContainer) && ...
                    isfield(currentContainer,currentField)

                candidateNames = convertToNames( ...
                    currentContainer.(currentField));

                if numel(candidateNames) == N

                    names = candidateNames;
                    break;
                end
            end
        end

        if ~isempty(names)
            break;
        end
    end

    % Generate default names if channel names are unavailable
    if isempty(names)

        names = arrayfun( ...
            @(channelNumber) ...
            sprintf('Ch%d',channelNumber), ...
            1:N, ...
            'UniformOutput',false)';
    end

    names = matlab.lang.makeUniqueStrings( ...
        names(:));
end

function names = convertToNames(inputNames)
% Convert different channel-name formats into a cell array.

    if isstring(inputNames)

        names = cellstr(inputNames(:));

    elseif iscategorical(inputNames)

        names = cellstr(inputNames(:));

    elseif ischar(inputNames)

        names = cellstr(inputNames);

    elseif iscell(inputNames)

        names = cell(numel(inputNames),1);

        for k = 1:numel(inputNames)

            if ischar(inputNames{k})

                names{k} = inputNames{k};

            elseif isstring(inputNames{k})

                names{k} = char(inputNames{k});

            elseif isnumeric(inputNames{k})

                names{k} = num2str(inputNames{k});

            else

                names{k} = sprintf('Ch%d',k);
            end
        end

    else

        names = {};
    end
end