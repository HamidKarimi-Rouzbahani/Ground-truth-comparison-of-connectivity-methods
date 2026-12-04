%% ========================================================================
% Standalone Figure 9: LMFIT and ANM directional organisation
%
% A: LMFIT patient-level directionality
% B: HUP088 LMFIT network
% C: ANM patient-level directionality
% D: HUP088 ANM network
% E: Patient-level ANM versus LMFIT directionality
%
% Data:
% - 56 HUP patients
% - 10 Mater patients
% - Mater patient rPB = mean of seizure-specific signed rPB values
%
% Direction:
% M(i,j) = source i -> target j
% Net flow = outgoing strength - incoming strength
%
% Display thresholds affect network panels only.
% No KNN training, no connecting arrows, no file saving.
%
% Requires Statistics and Machine Learning Toolbox.
%% ========================================================================

clc;
clear;
close all;

%% ======================== Configuration ========================

hupConnectivityFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Connectivity';

materConnectivityFolder = ...
    'G:\SEEG_reference\Code\Features\Mater_Features_Connectivity';

methodNames = {'LMFIT','ANM'};

numBands = 6;
bandIndex = 6;

networkPatientID = 'HUP088';

% Panel B: LMFIT network.
LMFIT_nodeThreshold = 0.092;
LMFIT_edgeThreshold = 0.71;

% Panel D: ANM network.
ANM_nodeThreshold = 0.265;
ANM_edgeThreshold = 0.45;

minimumDisplayedNodes = 2;
minimumNodeSize = 7;
maximumAdditionalNodeSize = 13;
minimumEdgeWidth = 0.8;
maximumAdditionalEdgeWidth = 4.2;

networkArrowSize = 10;
networkNodeFontSize = 9;
networkSeed = 42;

fontSize = 12;
barFontSize = 9;

barYLimits = [-1 1];
hupColor = [0.10 0.40 0.80];
materColor = [0.90 0.40 0.10];
purpleColor = [0.55 0.15 0.70];

assert(isfolder(hupConnectivityFolder), ...
    'HUP folder not found: %s',hupConnectivityFolder);

assert(isfolder(materConnectivityFolder), ...
    'Mater folder not found: %s',materConnectivityFolder);

assert(bandIndex>=1 && bandIndex<=numBands && ...
    bandIndex==round(bandIndex), ...
    'Invalid bandIndex.');

thresholdValues = [ ...
    LMFIT_nodeThreshold,LMFIT_edgeThreshold, ...
    ANM_nodeThreshold,ANM_edgeThreshold];

assert(all(isfinite(thresholdValues) & ...
    thresholdValues>=0 & thresholdValues<=1), ...
    'All network thresholds must be between 0 and 1.');

assert(minimumDisplayedNodes>=1 && ...
    minimumDisplayedNodes==round(minimumDisplayedNodes), ...
    'minimumDisplayedNodes must be a positive integer.');

%% ======================== HUP patients ========================

HUPList = { ...
    'HUP060','HUP064','HUP065','HUP070','HUP074','HUP075', ...
    'HUP080','HUP082','HUP086','HUP087','HUP088','HUP089', ...
    'HUP094','HUP097','HUP105','HUP106','HUP107','HUP111', ...
    'HUP112','HUP114','HUP116','HUP117','HUP123','HUP126', ...
    'HUP130','HUP133','HUP134','HUP135','HUP138','HUP139', ...
    'HUP140','HUP141','HUP142','HUP144','HUP146','HUP148', ...
    'HUP150','HUP151','HUP157','HUP158','HUP160','HUP162', ...
    'HUP163','HUP164','HUP166','HUP171','HUP172','HUP173', ...
    'HUP177','HUP179','HUP180','HUP181','HUP185','HUP187', ...
    'HUP188','HUP190'};

% Exact order matches HUPList.
HUPDuration = [ ...
    30;18;34;21;20;5;6;22;8;5;34;6;28;2;12;21;31;12;21;20; ...
    17;27;3;4;26;5;24;3;9;20;21;16;15;26;12;7;13;27;9;25; ...
    30;14;10;20;22;44;26;12;37;7;26;15;29;7;15;13];

%% ======================== Mater patients ========================

MaterList = { ...
    'Mater4023482','Mater4017651','Mater3952759', ...
    'Mater3781620','Mater3873552','Mater3647072', ...
    'Mater1146860','Mater1106636','Mater1077974','Mater3067071'};

% Seizure lists follow MaterList exactly.
MaterSeizureList = { ...
    1,[2 3 4 5],[4 5 6],[1 2 3 4 5 6], ...
    [1 2 3],[1 2 3 4],[1 2 3 4],[2 21 24],[1 2],[1 2 5]};

% Exact order matches MaterList.
MaterDuration = [5;22;13;12;12;7;29;11;3;15];

%% ======================== Combined patient information ========================

nHUP = numel(HUPList);
nMater = numel(MaterList);
nMethods = numel(methodNames);

patientList = [HUPList MaterList];
datasetLabel = [ ...
    repmat({'HUP'},1,nHUP), ...
    repmat({'Mater'},1,nMater)];

patientDuration = [HUPDuration;MaterDuration];
patientIDs = string(patientList(:));
datasets = string(datasetLabel(:));

nPatients = numel(patientList);

assert(nHUP==56 && nMater==10 && nPatients==66, ...
    'Expected 56 HUP and 10 Mater patients.');

assert(numel(HUPDuration)==nHUP && ...
    numel(MaterDuration)==nMater && ...
    numel(MaterSeizureList)==nMater, ...
    'Clinical information count mismatch.');

assert(numel(unique(patientIDs))==nPatients, ...
    'Patient IDs must be unique.');

networkPatientIndex = find(strcmp(HUPList,networkPatientID));

assert(isscalar(networkPatientIndex), ...
    'networkPatientID must occur once in HUPList.');

%% ======================== Load HUP connectivity ========================

rHUP = nan(nHUP,nMethods);
pHUP = nan(nHUP,nMethods);

% Store only the selected patient's networks.
selectedNetworks = cell(1,nMethods);

fprintf('\nLoading HUP connectivity...\n');

for p = 1:nHUP
    filename = resolveConnectivityFile( ...
        hupConnectivityFolder,[HUPList{p} '_Conn_Post']);

    B = load(filename);

    for a = 1:nMethods
        S = calculateAssociation( ...
            B,methodNames{a},numBands,bandIndex,filename);

        rHUP(p,a) = S.r;
        pHUP(p,a) = S.p;

        if p==networkPatientIndex
            selectedNetworks{a} = S;
        end
    end

    fprintf('%2d/%2d | %s | LMFIT rPB = %.4f | ANM rPB = %.4f\n', ...
        p,nHUP,HUPList{p},rHUP(p,1),rHUP(p,2));
end

if any(~isfinite(rHUP),'all')
    [badPatient,badMethod] = find(~isfinite(rHUP));

    for k = 1:numel(badPatient)
        fprintf(2,'Undefined HUP coefficient: %s, %s\n', ...
            HUPList{badPatient(k)},methodNames{badMethod(k)});
    end

    error('Undefined HUP associations. Check labels and net-flow variation.');
end

%% ======================== Load Mater connectivity ========================

rMater = nan(nMater,nMethods);
MaterSeizureR = cell(nMater,1);

seizurePatients = strings(0,1);
seizureNumbers = zeros(0,1);
seizureMethods = strings(0,1);
seizureRs = zeros(0,1);
seizurePs = zeros(0,1);

fprintf('\nLoading Mater connectivity...\n');

for m = 1:nMater
    seizureNumbersForPatient = MaterSeizureList{m};
    rr = nan(numel(seizureNumbersForPatient),nMethods);

    for q = 1:numel(seizureNumbersForPatient)
        seizureID = seizureNumbersForPatient(q);

        stem = sprintf('%s_Seizure%d_Conn_Post', ...
            MaterList{m},seizureID);

        filename = resolveConnectivityFile( ...
            materConnectivityFolder,stem);

        B = load(filename);

        if isfield(B,'patientID')
            assert(strcmp(char(string(B.patientID)),MaterList{m}), ...
                'Patient ID mismatch: %s',filename);
        end

        if isfield(B,'seizureID')
            storedSeizureID = str2double(string(B.seizureID));

            assert(isscalar(storedSeizureID) && ...
                isfinite(storedSeizureID) && ...
                storedSeizureID==seizureID, ...
                'Seizure ID mismatch: %s',filename);
        end

        for a = 1:nMethods
            S = calculateAssociation( ...
                B,methodNames{a},numBands,bandIndex,filename);

            rr(q,a) = S.r;

            seizurePatients(end+1,1) = string(MaterList{m});
            seizureNumbers(end+1,1) = seizureID;
            seizureMethods(end+1,1) = string(methodNames{a});
            seizureRs(end+1,1) = S.r;
            seizurePs(end+1,1) = S.p;
        end
    end

    assert(all(isfinite(rr),'all'), ...
        'Undefined seizure coefficients for %s.',MaterList{m});

    MaterSeizureR{m} = rr;

    % Average signed seizure-level coefficients within each patient.
    rMater(m,:) = mean(rr,1);

    fprintf('%s | %d seizures | LMFIT rPB = %.4f | ANM rPB = %.4f\n', ...
        MaterList{m},numel(seizureNumbersForPatient), ...
        rMater(m,1),rMater(m,2));
end

%% ======================== Patient-level results ========================

rCombined = [rHUP;rMater];

lmfitIndex = find(strcmp(methodNames,'LMFIT'));
anmIndex = find(strcmp(methodNames,'ANM'));

LMFIT = rCombined(:,lmfitIndex);
ANM = rCombined(:,anmIndex);

PatientAssociationTable = table( ...
    patientIDs,datasets,patientDuration,LMFIT,ANM, ...
    'VariableNames',{'PatientID','Dataset','DurationYears', ...
    'LMFIT_rPB','ANM_rPB'});

MaterSeizureTable = table( ...
    seizurePatients,seizureNumbers,seizureMethods,seizureRs,seizurePs, ...
    'VariableNames',{'PatientID','SeizureID','Method','rPB','Raw_p'});

%% ======================== Figure ========================

% Add extra room below both patient-bar rows for the rotated labels.
patientLabelGap = 150;
figureHeight = 1950+2*patientLabelGap;

fig = figure( ...
    'Color','w', ...
    'Units','pixels', ...
    'Position',[60 30 1500 figureHeight], ...
    'ToolBar','figure', ...
    'MenuBar','figure', ...
    'Name','Figure 9 - LMFIT and ANM', ...
    'NumberTitle','off');

set(fig,'PaperPositionMode','auto','InvertHardcopy','off');

% Keep the first row's original height and top margin in pixels.
originalFigureHeight = 1650;
topMargin = (1-0.825-0.140)*originalFigureHeight;
barHeight = 0.140*originalFigureHeight;
positionA = [0.080 1-(topMargin+barHeight)/figureHeight ...
    0.875 barHeight/figureHeight];

% Use the left half of each network row. The right halves are blank.
networkHeight = 275/figureHeight;
positionB = [0.085 (1320+patientLabelGap)/figureHeight 0.385 networkHeight];
positionC = [0.080 (1000+patientLabelGap)/figureHeight 0.875 barHeight/figureHeight];
positionD = [0.085 620/figureHeight 0.385 networkHeight];

% Keep the enlarged ANM-versus-LMFIT plot centered at the bottom.
comparisonWidth = 1.5*0.355;
comparisonHeight = 1.5*0.180*originalFigureHeight/figureHeight;
positionE = [(1-comparisonWidth)/2 ...
    0.050*originalFigureHeight/figureHeight comparisonWidth comparisonHeight];

%% ======================== Panel A: LMFIT ========================

axA = axes(fig,'Position',positionA);

plotPatientBars( ...
    axA,LMFIT,patientIDs,networkPatientID, ...
    'LMFIT - HUP and Mater Datasets', ...
    fontSize,barFontSize,barYLimits,purpleColor);

addPanelLabel(axA,'(A)');

%% ======================== Panel C: ANM ========================

axC = axes(fig,'Position',positionC);

plotPatientBars( ...
    axC,ANM,patientIDs,networkPatientID, ...
    'ANM - HUP and Mater Datasets', ...
    fontSize,barFontSize,barYLimits,purpleColor);

addPanelLabel(axC,'(C)');

%% ======================== Panels B/D: Selected networks ========================

networkPositions = [positionB;positionD];
networkPanelLabels = {'(B)','(D)'};

networkNodeThresholds = [LMFIT_nodeThreshold,ANM_nodeThreshold];
networkEdgeThresholds = [LMFIT_edgeThreshold,ANM_edgeThreshold];

networkR = nan(nMethods,1);
networkNodeCount = nan(nMethods,1);
networkEdgeCount = nan(nMethods,1);

for a = 1:nMethods
    ax = axes(fig,'Position',networkPositions(a,:));
    S = selectedNetworks{a};

    [networkNodeCount(a),networkEdgeCount(a)] = plotNetwork( ...
        ax,S,networkNodeThresholds(a),networkEdgeThresholds(a), ...
        minimumDisplayedNodes,minimumNodeSize, ...
        maximumAdditionalNodeSize,minimumEdgeWidth, ...
        maximumAdditionalEdgeWidth,networkArrowSize, ...
        networkNodeFontSize,networkSeed+networkPatientIndex, ...
        fontSize,sprintf('%s: %s',methodNames{a},networkPatientID));

    networkR(a) = S.r;
    addPanelLabel(ax,networkPanelLabels{a});
end

%% ======================== Panel E: ANM versus LMFIT ========================

axE = axes(fig,'Position',positionE);

assert(std(ANM)>0 && std(LMFIT)>0, ...
    'Insufficient variation for ANM versus LMFIT correlation.');

[directionR,directionP] = corr(ANM,LMFIT,'Type','Pearson');

hold(axE,'on');
drawRegressionFit(axE,ANM,LMFIT);

xline(axE,0,':','Color',[0.45 0.45 0.45], ...
    'HandleVisibility','off');

yline(axE,0,':','Color',[0.45 0.45 0.45], ...
    'HandleVisibility','off');

groupNames = ["HUP";"Mater"];
groupColors = [hupColor;materColor];
legendHandles = gobjects(2,1);
legendText = cell(2,1);

for k = 1:2
    mask = datasets==groupNames(k);

    legendHandles(k) = scatter( ...
        axE,ANM(mask),LMFIT(mask),65,groupColors(k,:),'filled', ...
        'MarkerEdgeColor','k','LineWidth',0.6, ...
        'MarkerFaceAlpha',0.85);

    legendHandles(k).DataTipTemplate.DataTipRows(end+1) = ...
        dataTipTextRow('Patient',cellstr(patientIDs(mask)));

    legendText{k} = sprintf('%s (n = %d)', ...
        char(groupNames(k)),sum(mask));
end

xlabel(axE,'ANM SZ-Net Flow Association (r_{pb})', ...
    'Interpreter','tex','FontSize',fontSize,'FontWeight','bold');

ylabel(axE,'LMFIT SZ-Net Flow Association (r_{pb})', ...
    'Interpreter','tex','FontSize',fontSize,'FontWeight','bold');

title(axE, ...
    {'Patient-Level ANM versus LMFIT', ...
     correlationTitle(directionR,directionP,nPatients)}, ...
    'FontSize',fontSize,'FontWeight','bold');

legend(axE,legendHandles,legendText, ...
    'Location','best','Box','off','FontSize',10);

xRange = [min([ANM;0]),max([ANM;0])];
yRange = [min([LMFIT;0]),max([LMFIT;0])];

xPad = max(0.03,0.08*diff(xRange));
yPad = max(0.03,0.08*diff(yRange));

xlim(axE,xRange+[-xPad xPad]);
ylim(axE,yRange+[-yPad yPad]);

set(axE,'FontSize',fontSize-1,'LineWidth',1.2, ...
    'FontWeight','bold','TickDir','out', ...
    'GridAlpha',0.15,'Layer','top');

grid(axE,'on');
box(axE,'on');
hold(axE,'off');

addPanelLabel(axE,'(E)');

%% ======================== Report results ========================

Figure9NetworkTable = table( ...
    string(methodNames(:)), ...
    repmat(string(networkPatientID),nMethods,1), ...
    networkR,networkNodeThresholds(:),networkEdgeThresholds(:), ...
    networkNodeCount,networkEdgeCount, ...
    'VariableNames',{'Method','PatientID','rPB', ...
    'NodeThreshold','EdgeThreshold','DisplayedNodes','RetainedEdges'});

comparisonNames = [ ...
    "ANM versus LMFIT: combined"; ...
    "ANM versus LMFIT: HUP"; ...
    "ANM versus LMFIT: Mater"; ...
    "Duration versus LMFIT: combined"; ...
    "Duration versus ANM: combined"];

reportN = nan(5,1);
reportR = nan(5,1);
reportP = nan(5,1);

reportN(1) = nPatients;
reportR(1) = directionR;
reportP(1) = directionP;

for k = 1:2
    mask = datasets==groupNames(k);
    reportN(k+1) = sum(mask);

    if sum(mask)>=3 && std(ANM(mask))>0 && std(LMFIT(mask))>0
        [reportR(k+1),reportP(k+1)] = corr( ...
            ANM(mask),LMFIT(mask),'Type','Pearson');
    end
end

validLMFITDuration = isfinite(patientDuration) & isfinite(LMFIT);
durationX = patientDuration(validLMFITDuration);
durationY = LMFIT(validLMFITDuration);
reportN(4) = numel(durationX);

if reportN(4)>=3 && std(durationX)>0 && std(durationY)>0
    [reportR(4),reportP(4)] = corr(durationX,durationY,'Type','Pearson');
end

validANMDuration = isfinite(patientDuration) & isfinite(ANM);
reportN(5) = sum(validANMDuration);

if reportN(5)>=3 && ...
    std(patientDuration(validANMDuration))>0 && ...
    std(ANM(validANMDuration))>0

    [reportR(5),reportP(5)] = corr( ...
        patientDuration(validANMDuration), ...
        ANM(validANMDuration),'Type','Pearson');
end

Figure9CorrelationTable = table( ...
    comparisonNames,reportN,reportR,reportP, ...
    'VariableNames',{'Comparison','N_Patients','Pearson_r','Raw_p'});

fprintf('\nSelected network settings:\n');
disp(Figure9NetworkTable);

fprintf('\nFigure 9 correlations:\n');
disp(Figure9CorrelationTable);

fprintf('\nPatient-level associations:\n');
disp(PatientAssociationTable);

drawnow;

fprintf('\nAnalysis completed. No files were saved.\n');

%% ========================================================================
% Local functions
%% ========================================================================

function filename = resolveConnectivityFile(folder,stem)

    filename = fullfile(folder,[stem '.mat']);

    if isfile(filename)
        return;
    end

    filename = fullfile(folder,[stem '(1).mat']);

    assert(isfile(filename), ...
        'Missing connectivity file: %s', ...
        fullfile(folder,[stem '.mat']));
end

function S = calculateAssociation(B,method,numBands,bandIndex,filename)

    assert(isfield(B,'Conn_Post') && ...
        isfield(B.Conn_Post,method) && ...
        isfield(B,'label') && ...
        isfield(B.label,'SZ_idx') && ...
        isfield(B.label,'NZ_idx'), ...
        'Missing connectivity or SZ/NZ labels: %s (%s)',filename,method);

    C = double(B.Conn_Post.(method));
    N = size(C,1);

    assert(isreal(C) && size(C,2)==N && ndims(C)<=3 && ...
        size(C,3)>=numBands && mod(size(C,3),numBands)==0, ...
        'Expected N-by-N-by-(bands*windows): %s (%s)',filename,method);

    % Preserve the previous Figure 9 SZ/NZ selection.
    sz = unique(double(B.label.SZ_idx(:)));
    nz = unique(double(B.label.NZ_idx(:)));
    indices = [sz;nz];

    assert(~isempty(sz) && ~isempty(nz) && ...
        all(isfinite(indices)) && ...
        all(indices>=1 & indices<=N & indices==round(indices)) && ...
        isempty(intersect(sz,nz)), ...
        'Invalid or overlapping SZ/NZ indices: %s',filename);

    selectedMatrices = bandIndex:numBands:size(C,3);

    M = mean(C(:,:,selectedMatrices),3,'omitnan');
    M(~isfinite(M)) = 0;
    M(1:N+1:end) = 0;

    keep = sort(unique(indices));
    M = M(keep,keep);

    % Positive normalisation factor preserves signed flow orientation.
    scale = max(abs(M),[],'all');

    if scale>0
        M = M/scale;
    else
        M(:) = 0;
    end

    zone = double(ismember(keep,sz));
    flow = sum(M,2)-sum(M,1)';

    r = NaN;
    p = NaN;

    if numel(flow)>=3 && std(flow)>0 && std(zone)>0
        [r,p] = corr(zone,flow,'Type','Pearson');
    end

    flowScale = max(abs(flow));

    if flowScale>0
        importance = abs(flow)/flowScale;
    else
        importance = zeros(size(flow));
    end

    names = getChannelNames(B,B.label,N);

    S = struct();
    S.M = M;
    S.Names = names(keep);
    S.Zone = zone;
    S.Flow = flow;
    S.Importance = importance;
    S.r = r;
    S.p = p;
end

function plotPatientBars( ...
        ax,r,patientIDs,highlightID,ttl,fontSize,tickFontSize, ...
        yLimits,highlightColor)

    r = r(:);
    patientIDs = string(patientIDs(:));

    [sortedR,order] = sort(r,'descend');
    n = numel(sortedR);

    colors = repmat([0.55 0.55 0.55],n,1);

    positive = sortedR>0.20;
    negative = sortedR<-0.20;

    colors(positive,:) = ...
        repmat([0.85 0.15 0.15],sum(positive),1);

    colors(negative,:) = ...
        repmat([0.15 0.40 0.80],sum(negative),1);

    originalIndex = find(patientIDs==string(highlightID));

    assert(isscalar(originalIndex), ...
        'Highlighted patient must occur once.');

    selectedPosition = find(order==originalIndex);
    colors(selectedPosition,:) = highlightColor;

    b = bar(ax,1:n,sortedR, ...
        'FaceColor','flat','EdgeColor','none');

    b.CData = colors;

    b.DataTipTemplate.DataTipRows(end+1) = ...
        dataTipTextRow('Patient',cellstr(patientIDs(order)));

    hold(ax,'on');

    yline(ax,0,'k-','LineWidth',1.1);
    yline(ax,0.20,'r--','LineWidth',1.1);
    yline(ax,-0.20,'b--','LineWidth',1.1);

    set(ax, ...
        'XTick',1:n, ...
        'XTickLabel',cellstr(patientIDs(order)), ...
        'FontSize',tickFontSize, ...
        'FontWeight','bold', ...
        'LineWidth',1.2, ...
        'TickDir','out', ...
        'XAxisLocation','bottom', ...
        'YAxisLocation','left', ...
        'GridAlpha',0.15, ...
        'Layer','top', ...
        'Box','off');

    xtickangle(ax,90);
    xlim(ax,[0.3 n+0.7]);
    ylim(ax,yLimits);
    yticks(ax,-1:0.2:1);
    grid(ax,'on');

    ylabel(ax,{'Ictal-Related SOZ','Association (r_{pb})'}, ...
        'Interpreter','tex', ...
        'FontSize',fontSize,'FontWeight','bold');

    title(ax,ttl,'FontSize',fontSize+2,'FontWeight','bold');

    % Keep the complete frame without mirrored upper/right ticks.
    xl = ax.XLim;
    yl = ax.YLim;

    line(ax,xl,[yl(2) yl(2)], ...
        'Color',ax.XColor,'LineWidth',ax.LineWidth, ...
        'Clipping','off','HandleVisibility','off');

    line(ax,[xl(2) xl(2)],yl, ...
        'Color',ax.YColor,'LineWidth',ax.LineWidth, ...
        'Clipping','off','HandleVisibility','off');

    hold(ax,'off');
end

function [nNodes,nEdges] = plotNetwork( ...
        ax,S,nodeThreshold,edgeThreshold,minNodes, ...
        minNodeSize,extraNodeSize,minEdgeWidth,extraEdgeWidth, ...
        arrowSize,nodeFontSize,seed,fontSize,ttl)

    nodeMask = S.Importance>=nodeThreshold;
    nRetain = min(minNodes,numel(nodeMask));

    if sum(nodeMask)<nRetain
        [~,nodeOrder] = sort(S.Importance,'descend');
        nodeMask(nodeOrder(1:nRetain)) = true;
    end

    M = S.M;
    M(abs(M)<edgeThreshold) = 0;
    M(~nodeMask,:) = 0;
    M(:,~nodeMask) = 0;

    selected = find(nodeMask);
    names = S.Names(selected);

    G = digraph(M(selected,selected),names);

    previousRNG = rng;
    cleanup = onCleanup(@() rng(previousRNG));
    rng(seed,'twister');

    h = plot(ax,G, ...
        'Layout','force', ...
        'Iterations',500, ...
        'NodeLabel',names);

    colors = repmat([0.10 0.45 0.75],numel(selected),1);
    isSOZ = S.Zone(selected)==1;

    colors(isSOZ,:) = ...
        repmat([0.85 0.10 0.10],sum(isSOZ),1);

    h.NodeColor = colors;

    h.MarkerSize = ...
        minNodeSize+extraNodeSize*S.Importance(selected);

    if numedges(G)>0
        magnitudes = abs(G.Edges.Weight);
        edgeRange = max(magnitudes)-min(magnitudes);

        if edgeRange>0
            h.LineWidth = minEdgeWidth+extraEdgeWidth* ...
                (magnitudes-min(magnitudes))/edgeRange;
        else
            h.LineWidth = repmat( ...
                minEdgeWidth+extraEdgeWidth/2,numedges(G),1);
        end

        h.EdgeColor = [0 0 0];
    end

    h.ArrowSize = arrowSize;
    h.NodeFontSize = nodeFontSize;

    title(ax,ttl,'FontSize',fontSize+1, ...
        'FontWeight','bold','Interpreter','none');

    axis(ax,'off');

    nNodes = sum(nodeMask);
    nEdges = numedges(G);
end

function drawRegressionFit(ax,x,y)

    model = fitlm(x,y);
    xFit = linspace(min(x),max(x),250)';

    [yFit,ci] = predict(model,xFit, ...
        'Alpha',0.05,'Prediction','curve');

    patch(ax,[xFit;flipud(xFit)], ...
        [ci(:,1);flipud(ci(:,2))],[0.55 0.55 0.55], ...
        'FaceAlpha',0.22, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    plot(ax,xFit,yFit,'k--', ...
        'LineWidth',2,'HandleVisibility','off');
end

function txt = correlationTitle(r,p,n)

    if p<0.001
        txt = sprintf( ...
            'Pearson r = %.3f, p < 0.001, n = %d',r,n);
    else
        txt = sprintf( ...
            'Pearson r = %.3f, p = %.3f, n = %d',r,p,n);
    end
end

function addPanelLabel(ax,label)

    fig = ancestor(ax,'figure');
    pos = ax.Position;

    annotation(fig,'textbox', ...
        [max(0.004,pos(1)-0.052), ...
         pos(2)+pos(4)+0.004,0.045,0.022], ...
        'String',label, ...
        'EdgeColor','none', ...
        'FontSize',13, ...
        'FontWeight','bold', ...
        'Margin',0, ...
        'VerticalAlignment','middle');
end

function names = getChannelNames(B,lab,N)

    names = {};

    fields = { ...
        'channel_names','channelNames','ChannelNames', ...
        'channels','Channels','labels','Labels'};

    containers = {B,lab};

    for c = 1:numel(containers)
        T = containers{c};

        for f = 1:numel(fields)
            if isstruct(T) && isfield(T,fields{f})
                candidate = convertChannelNames(T.(fields{f}));

                if numel(candidate)==N
                    names = candidate;
                    break;
                end
            end
        end

        if ~isempty(names)
            break;
        end
    end

    if isempty(names)
        names = arrayfun( ...
            @(k) sprintf('Ch%d',k), ...
            (1:N)','UniformOutput',false);
    end

    names = matlab.lang.makeUniqueStrings(names(:));
end

function names = convertChannelNames(x)

    if isstring(x) || iscategorical(x)
        names = cellstr(x(:));

    elseif ischar(x)
        names = cellstr(x);

    elseif iscell(x)
        names = cell(numel(x),1);

        for k = 1:numel(x)
            if ischar(x{k})
                names{k} = x{k};

            elseif isstring(x{k}) && isscalar(x{k})
                names{k} = char(x{k});

            elseif isnumeric(x{k})
                names{k} = num2str(x{k});

            else
                names{k} = sprintf('Ch%d',k);
            end
        end

    else
        names = {};
    end
end