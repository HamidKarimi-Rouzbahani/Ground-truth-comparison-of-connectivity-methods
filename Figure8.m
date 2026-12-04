%% ========================================================================
% Figure 8: Directional organisation and localisation performance
%
% Row 1:
% A - Spiking simulation directional associations
%
% Row 2:
% B - Combined HUP and Mater directional associations
%
% Row 3:
% C - Clinical versus simulation median signed associations
% D - Clinical median absolute associations versus median LOPO accuracy
% E - Clinical signed associations by connectivity method family
%
% No HUP088 network panels.
% No arrows.
% No automatic file saving.
%
% Requires Statistics and Machine Learning Toolbox.
%% ========================================================================

clc;
clear;
close all;

%% ======================== Configuration ========================

simulationFolder = ...
    'G:\SEEG_reference\Code\Features\Simulation_Features_Connectivity';

hupFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Connectivity';

materFolder = ...
    'G:\SEEG_reference\Code\Features\Mater_Features_Connectivity';

HUPFeatureFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Graph';

MaterFeatureFolder = ...
    'G:\SEEG_reference\Code\Features\Mater_Features_Graph';

algList = { ...
    'GC','DTF','PDC','PSI','DC','GD', ...
    'IGCI','CDS','RECI','ANM','CCE','DI','LMFIT'};

numBands = 6;
bandIndex = 6;
fontSize = 12;

numNeighbors = 10;
classes = [0 1];

% Preserve the original correlation-panel display limits.
panelC_XLimits = [-0.4 0.3];
panelC_YLimits = [-0.52 0.52];

panelD_XLimits = [0.05 0.4];
panelD_YLimits = [0.48 0.6];

assert(bandIndex>=1 && bandIndex<=numBands && ...
    bandIndex==round(bandIndex), ...
    'Invalid connectivity band index.');

requiredFolders = { ...
    simulationFolder,hupFolder,materFolder, ...
    HUPFeatureFolder,MaterFeatureFolder};

for k = 1:numel(requiredFolders)
    assert(isfolder(requiredFolders{k}), ...
        'Folder not found: %s',requiredFolders{k});
end

%% ======================== Patient lists ========================

simulationIDs = arrayfun( ...
    @(r) sprintf('Data2R%d',r), ...
    1:10,'UniformOutput',false);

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

% Each Mater patient contributes one patient-level association per method.
MaterList = { ...
    'Mater1077974','Mater1106636','Mater1146860', ...
    'Mater3067071','Mater3647072','Mater3781620','Mater3873552', ...
    'Mater3952759','Mater4017651','Mater4023482'};

% Aligned with MaterList.
MaterSeizureList = { ...
    [1 2],[2 21 24],[1 2 3 4],[1 2 5], ...
    [1 2 3 4],[1 2 3 4 5 6],[1 2 3], ...
    [4 5 6],[2 3 4 5],1};

nAlgorithms = numel(algList);

CombinedList = [HUPList MaterList];

CombinedFolders = [ ...
    repmat({HUPFeatureFolder},1,numel(HUPList)), ...
    repmat({MaterFeatureFolder},1,numel(MaterList))];

assert(numel(HUPList)==56 && numel(MaterList)==10 && ...
    numel(CombinedList)==66, ...
    'Expected 56 HUP and 10 Mater patients.');

assert(numel(unique(CombinedList))==66, ...
    'Patient IDs must be unique.');

%% ======================== Combined 66-patient LOPO KNN ========================

% Algorithm columns follow algList exactly.
% All 30 graph features are retained.
% Imputation and standardisation use training data only.

rng(1,'twister');

CombinedResults = runCohortLOPO( ...
    CombinedList,CombinedFolders,algList, ...
    classes,numNeighbors,'Combined HUP and Mater');

assert(isequal(size(CombinedResults.AccuracyMean), ...
    [66 nAlgorithms]), ...
    'Unexpected combined accuracy matrix size.');

assert(all(isfinite(CombinedResults.AccuracyMean),'all'), ...
    'Combined accuracy matrix contains nonfinite values.');

Results_Combined = median(CombinedResults.AccuracyMean,1);

printAccuracySummary( ...
    CombinedResults,algList,'Combined 66-patient');

fprintf('\nResults_Combined in algList order:\n');
fprintf('%.6f ',Results_Combined);
fprintf('\n');

CombinedBATable = table( ...
    string(algList(:)),Results_Combined(:), ...
    'VariableNames',{'Algorithm','MedianBalancedAccuracy'});

PatientBATable = array2table( ...
    CombinedResults.AccuracyMean, ...
    'VariableNames',algList, ...
    'RowNames',CombinedList(:));

%% ======================== Algorithm colours ========================

blueGreen = [ ...
    zeros(6,1), ...
    linspace(0.3,0.8,6)', ...
    linspace(0.8,0.2,6)'];

redYellow = [ ...
    linspace(0.8,1,6)', ...
    linspace(0,0.9,6)', ...
    zeros(6,1)];

algColors = [blueGreen;redYellow;0.6 0.2 0.8];

%% ======================== Ictal directional associations ========================

% Selected-band mean ictal connectivity:
% signed net flow = outgoing strength - incoming strength.
% rPB = Pearson correlation between binary SOZ label and signed net flow.
%
% No Post-minus-Pre subtraction.
% No network display thresholds are applied.

simulationR = readPostAssociation( ...
    simulationFolder,simulationIDs,algList,bandIndex,numBands);

hupR = readPostAssociation( ...
    hupFolder,HUPList,algList,bandIndex,numBands);

[materR,MaterSeizureR,MaterSeizureIDs] = readMaterAssociation( ...
    materFolder,MaterList,MaterSeizureList, ...
    algList,bandIndex,numBands);

clinicalR = [hupR;materR];

completeSimulation = all(isfinite(simulationR),2);
completeHUP = all(isfinite(hupR),2);

if ~all(completeSimulation) || ~all(completeHUP)
    error([ ...
        'Undefined rPB values. Check constant connectivity or flow.\n' ...
        'Simulation: %s\nHUP: %s'], ...
        strjoin(simulationIDs(~completeSimulation),', '), ...
        strjoin(HUPList(~completeHUP),', '));
end

assert(all(isfinite(clinicalR),'all'), ...
    'Clinical associations contain nonfinite values.');

%% ======================== Summaries ========================

simulationSummary = summariseAssociation(simulationR,algList);
hupSummary = summariseAssociation(hupR,algList);
materSummary = summariseAssociation(materR,algList);
clinicalSummary = summariseAssociation(clinicalR,algList);

simulationMedian = simulationSummary.Median_rPB;
hupMedian = hupSummary.Median_rPB;
materMedian = materSummary.Median_rPB;
clinicalMedian = clinicalSummary.Median_rPB;

% First take the absolute patient-level coefficient;
% then calculate the median across patients.
% Mater patient-level coefficients are means of signed seizure coefficients.
clinicalAbsMedian = median(abs(clinicalR),1)';

fprintf('\nHUP summary:\n');
disp(hupSummary);

fprintf('\nMater summary:\n');
disp(materSummary);

fprintf('\nCombined clinical summary:\n');
disp(clinicalSummary);

comparisonTable = table( ...
    string(algList(:)),simulationMedian,clinicalMedian, ...
    clinicalAbsMedian,Results_Combined(:), ...
    'VariableNames',{'Algorithm','SimulationMedian_rPB', ...
    'ClinicalMedian_rPB','ClinicalMedianAbs_rPB','CombinedMedianBA'});

disp(comparisonTable);

%% ======================== Clinical method family comparison ========================

frequencyMethods = {'GC','DTF','PDC','PSI','DC','GD'};
informationMethods = {'IGCI','CDS','RECI','ANM','CCE','DI'};
methods = [frequencyMethods informationMethods];
[found,familyColumns] = ismember(methods,algList);
assert(all(found),'Method family list does not match algList.');

familyR = clinicalR(:,familyColumns);
frequencyColumns = 1:numel(frequencyMethods);
informationColumns = numel(frequencyMethods) + (1:numel(informationMethods));
patientIDs = CombinedList(:);
cohort = [repmat("HUP",numel(HUPList),1); ...
          repmat("Mater",numel(MaterList),1)];
rScale = sqrt(2)/2;

SignedMethodTable = array2table(familyR, ...
    'VariableNames', methods, 'RowNames', patientIDs);

AbsoluteMethodTable = array2table(abs(familyR), ...
    'VariableNames', methods, 'RowNames', patientIDs);

Frequency_rPB = familyR(:, frequencyColumns);
Information_rPB = familyR(:, informationColumns);

%% Calculate within-patient family means

frequencySigned = mean(Frequency_rPB, 2);
informationSigned = mean(Information_rPB, 2);

frequencyAbsolute = mean(abs(Frequency_rPB), 2);
informationAbsolute = mean(abs(Information_rPB), 2);

PatientMeans = table(string(patientIDs), cohort, ...
    frequencySigned, informationSigned, ...
    informationSigned - frequencySigned, ...
    frequencyAbsolute, informationAbsolute, ...
    informationAbsolute - frequencyAbsolute, ...
    'VariableNames', {'PatientID','Cohort', ...
    'FrequencySigned','InformationSigned','SignedDiff', ...
    'FrequencyAbsolute','InformationAbsolute','AbsoluteDiff'});

%% Two-sided paired t-tests and JZS Bayes factors

signedResult = compareFamilies( ...
    "Signed_rPB", frequencySigned, informationSigned, rScale);

absoluteResult = compareFamilies( ...
    "Absolute_rPB", frequencyAbsolute, informationAbsolute, rScale);

Results = [signedResult; absoluteResult];

fprintf('\nFrequency methods: %s\n', strjoin(frequencyMethods, ', '));
fprintf('Information-theory methods: %s\n', ...
    strjoin(informationMethods, ', '));
fprintf('Raw patient-method values: %d frequency, %d information.\n', ...
    numel(Frequency_rPB), numel(Information_rPB));
fprintf('Paired tests: %d patients. Difference = information - frequency.\n', ...
    height(PatientMeans));
fprintf('Two-sided tests. JZS Cauchy scale = %.6f.\n\n', rScale);

disp(Results);

%% ======================== Three-row figure ========================

fig = figure( ...
    'Color','w', ...
    'Units','pixels', ...
    'Position',[40 40 1800 1250], ...
    'ToolBar','figure', ...
    'MenuBar','figure', ...
    'Name','Figure 8 - Directional Organisation', ...
    'NumberTitle','off');

set(fig,'PaperPositionMode','auto','InvertHardcopy','off');

%% ======================== Panel A: Simulation ========================

axA = axes(fig,'Position',[0.065 0.770 0.90 0.185]);

plotMedianAssociation( ...
    axA,simulationR,algList,fontSize,'Spiking Simulation');

addPanelLabel(axA,'(A)');

%% ======================== Panel B: Clinical data ========================

axB = axes(fig,'Position',[0.065 0.475 0.90 0.185]);

plotMedianAssociation( ...
    axB,clinicalR,algList,fontSize, ...
    'Real Human Data - HUP & Mater Datasets');

addPanelLabel(axB,'(B)');

%% ======================== Panel C: Clinical versus simulation ========================

axC = axes(fig,'Position',[0.075 0.125 0.235 0.220]);

[hLegend,RC,PC] = plotCorrelationPanel( ...
    axC,clinicalMedian,simulationMedian,algColors, ...
    {'HUP & Mater Datasets', ...
     'Median Ictal SOZ-Net Flow Association (r_{PB})'}, ...
    {'Spiking Simulation', ...
     'Median Ictal SOZ-Net Flow Association (r_{PB})'}, ...
    panelC_XLimits,panelC_YLimits,fontSize);

addPanelLabel(axC,'(C)');

%% ======================== Panel D: Directionality versus accuracy ========================

axD = axes(fig,'Position',[0.390 0.125 0.235 0.220]);

[~,RD,PD] = plotCorrelationPanel( ...
    axD,clinicalAbsMedian,Results_Combined(:),algColors, ...
    {'HUP & Mater Datasets', ...
     'Median Absolute Ictal SOZ-Net Flow Association (|r_{PB}|)'}, ...
    'HUP & Mater Datasets Median Accuracy', ...
    panelD_XLimits,panelD_YLimits,fontSize);

addPanelLabel(axD,'(D)');

%% ======================== Panel E: Method family comparison ========================

axE = axes(fig,'Position',[0.705 0.125 0.235 0.220]);
boxplot(axE,[frequencySigned informationSigned], ...
    'Labels',{'Frequency-domain','Information-theoretic'}, ...
    'Colors',[0.30 0.30 0.30],'Symbol','','Widths',0.50);
hold(axE,'on');
yline(axE,0,'k--','LineWidth',1,'HandleVisibility','off');

% Reuse each patient's horizontal offset in both families.
nPatients = height(PatientMeans);
jitter = 0.20 * (2 * mod((1:nPatients)' * 0.61803398875,1) - 1);
isHUP = cohort == "HUP";
hHUP = scatter(axE,1+jitter(isHUP),frequencySigned(isHUP), ...
    18,[0.30 0.63 0.83],'filled');
hMater = scatter(axE,1+jitter(~isHUP),frequencySigned(~isHUP), ...
    18,[0.85 0.33 0.10],'filled');
scatter(axE,2+jitter(isHUP),informationSigned(isHUP), ...
    18,[0.30 0.63 0.83],'filled','HandleVisibility','off');
scatter(axE,2+jitter(~isHUP),informationSigned(~isHUP), ...
    18,[0.85 0.33 0.10],'filled','HandleVisibility','off');

ylabel(axE,'Ictal SOZ-Net Flow Association (r_{PB})','FontSize',fontSize);
title(axE,sprintf('p = %.3g   |   BF_{10} = %.3g', ...
    signedResult.pTwoSided,signedResult.BF10),'FontSize',fontSize);
set(axE,'FontSize',fontSize,'Box','off','Layer','top');
xlim(axE,[0.5 2.5]);
ylim(axE,[min(-0.4,min([frequencySigned;informationSigned])-0.025) ...
          max(0.53,max([frequencySigned;informationSigned])+0.025)]);
addPanelLabel(axE,'(E)');
hold(axE,'off');

cohortLegend = legend(axE,[hHUP hMater], ...
    {sprintf('HUP (n = %d)',numel(HUPList)), ...
     sprintf('Mater (n = %d)',numel(MaterList))}, ...
    'Orientation','horizontal','FontSize',11,'Box','off');
cohortLegend.Units = 'normalized';
cohortLegend.Position = [0.695 0.027 0.255 0.025];

%% ======================== Shared algorithm legend ========================

lgd = legend( ...
    axC,hLegend,algList, ...
    'Orientation','horizontal', ...
    'NumColumns',13, ...
    'FontSize',11, ...
    'Box','off');

lgd.Units = 'normalized';
lgd.Position = [0.070 0.027 0.550 0.025];

%% ======================== Report correlations ========================

correlationTable = table( ...
    ["C: HUP+Mater vs Simulation signed median rPB"; ...
     "D: HUP+Mater median abs(rPB) vs combined LOPO median BA"], ...
    [RC;RD],[PC;PD],repmat(nAlgorithms,2,1), ...
    'VariableNames',{'Comparison','Pearson_r','Raw_p','N_Methods'});

fprintf('\nAcross-method Pearson correlations:\n');
disp(correlationTable);

drawnow;

% All results remain in the workspace.
% No files or directories are created.

%% ========================================================================
% Local functions
%% ========================================================================

function R = readPostAssociation(folder,ids,methods,bandIndex,numBands)

    assert(isfolder(folder),'Folder not found: %s',folder);

    R = nan(numel(ids),numel(methods));

    for s = 1:numel(ids)
        file = resolveConnFile(folder,[ids{s} '_Conn_Post']);
        D = load(file,'Conn_Post','label');

        for a = 1:numel(methods)
            [~,~,~,zone,flow] = postMatrix( ...
                D,methods{a},bandIndex,numBands,file);

            if numel(flow)>=3 && std(flow)>0 && std(zone)>0
                R(s,a) = corr(zone,flow,'Type','Pearson');
            else
                fprintf('Undefined rPB: %s, %s\n',ids{s},methods{a});
            end
        end
    end
end

function [R,seizureR,seizureIDs] = readMaterAssociation( ...
        folder,patients,seizures,methods,bandIndex,numBands)

    R = nan(numel(patients),numel(methods));
    seizureR = cell(numel(patients),1);
    seizureIDs = cell(numel(patients),1);

    for m = 1:numel(patients)
        ids = arrayfun( ...
            @(q) sprintf('%s_Seizure%d',patients{m},q), ...
            seizures{m},'UniformOutput',false);

        rr = readPostAssociation( ...
            folder,ids,methods,bandIndex,numBands);

        assert(all(isfinite(rr),'all'), ...
            'Undefined seizure-level associations for %s.',patients{m});

        % Each seizure uses its own SOZ/NZ labels.
        % Each patient's seizures have equal weight.
        R(m,:) = mean(rr,1);
        seizureR{m} = rr;
        seizureIDs{m} = ids;

        fprintf('%s | %d seizures | one value per patient and method\n', ...
            patients{m},numel(ids));
    end
end

function filename = resolveConnFile(folder,stem)

    filename = fullfile(folder,[stem '.mat']);
    if isfile(filename)
        return;
    end

    filename = fullfile(folder,[stem '(1).mat']);

    assert(isfile(filename),'Missing file: %s', ...
        fullfile(folder,[stem '.mat']));
end

function [M,keep,N,zone,flow] = postMatrix( ...
        D,method,bandIndex,numBands,file)

    assert(isfield(D,'Conn_Post') && ...
        isfield(D.Conn_Post,method) && ...
        isfield(D,'label') && ...
        isfield(D.label,'SZ_idx') && ...
        isfield(D.label,'NZ_idx'), ...
        'Missing connectivity or SOZ/NZ labels: %s (%s)',file,method);

    soz = unique(double(D.label.SZ_idx(:)));
    nz = unique(double(D.label.NZ_idx(:)));

    % Preserve the supplied code's handling of PZ.
    if isfield(D.label,'PZ_idx')
        nz = unique([nz;double(D.label.PZ_idx(:))]);
    end

    indices = [soz;nz];

    assert(~isempty(soz) && ~isempty(nz) && ...
        all(isfinite(indices)) && ...
        all(indices>=1 & indices==round(indices)) && ...
        isempty(intersect(soz,nz)), ...
        'Invalid or overlapping SOZ/NZ indices: %s',file);

    C = double(D.Conn_Post.(method));

    assert(isreal(C) && size(C,1)==size(C,2) && ...
        ndims(C)<=3 && size(C,3)>=numBands && ...
        mod(size(C,3),numBands)==0, ...
        'Expected N-by-N-by-(numBands*windows): %s (%s)',file,method);

    N = size(C,1);
    assert(all(indices<=N),'Channel indices exceed matrix size: %s',file);

    keep = sort(unique(indices));
    zone = double(ismember(keep,soz));

    M = mean(C(:,:,bandIndex:numBands:end),3,'omitnan');
    M(~isfinite(M)) = 0;
    M(1:N+1:end) = 0;
    M = M(keep,keep);

    scale = max(abs(M(:)));

    if scale>0
        M = M/scale;
    else
        M(:) = 0;
    end

    flow = sum(M,2)-sum(M,1)';
end

function T = summariseAssociation(R,algList)

    n = numel(algList);
    medianR = nan(n,1);
    q1R = nan(n,1);
    q3R = nan(n,1);
    validN = zeros(n,1);

    for a = 1:n
        values = R(:,a);
        values = values(isfinite(values));
        validN(a) = numel(values);

        if ~isempty(values)
            medianR(a) = median(values);
            quartiles = prctile(values,[25 75]);
            q1R(a) = quartiles(1);
            q3R(a) = quartiles(2);
        end
    end

    T = table(string(algList(:)),medianR,q1R,q3R,validN, ...
        'VariableNames',{'Algorithm','Median_rPB','Q1','Q3','ValidN'});
end

function plotMedianAssociation(ax,R,algList,fontSize,titleText)

    T = summariseAssociation(R,algList);
    assert(all(T.ValidN>0), ...
        'At least one method has no valid association values.');

    [sortedMedian,order] = sort(T.Median_rPB,'descend');
    q1 = T.Q1(order);
    q3 = T.Q3(order);
    n = numel(algList);

    colors = repmat([0.55 0.55 0.55],n,1);
    positive = sortedMedian>0.20;
    negative = sortedMedian<-0.20;

    colors(positive,:) = ...
        repmat([0.85 0.15 0.15],sum(positive),1);
    colors(negative,:) = ...
        repmat([0.15 0.40 0.80],sum(negative),1);

    hold(ax,'on');

    b = bar(ax,1:n,sortedMedian, ...
        'FaceColor','flat','EdgeColor','none','BarWidth',0.7);
    b.CData = colors;

    for j = 1:n
        values = R(:,order(j));
        values = values(isfinite(values));

        if numel(values)>1
            offsets = linspace(-0.16,0.16,numel(values))';
        else
            offsets = 0;
        end

        scatter(ax,j+offsets,values,22,'k','filled', ...
            'MarkerFaceAlpha',0.55,'HandleVisibility','off');
    end

    errorbar(ax,1:n,sortedMedian, ...
        sortedMedian-q1,q3-sortedMedian, ...
        'k','LineStyle','none','LineWidth',1.2, ...
        'CapSize',8,'HandleVisibility','off');

    yline(ax,0,'k-','HandleVisibility','off');
    yline(ax,0.20,'r--','HandleVisibility','off');
    yline(ax,-0.20,'b--','HandleVisibility','off');

    set(ax,'XTick',1:n,'XTickLabel',algList(order), ...
        'YTick',-1:0.2:1,'FontSize',fontSize-2, ...
        'LineWidth',1.2,'TickDir','in', ...
        'GridAlpha',0.15,'Layer','top');

    xlim(ax,[0.3 n+0.7]);
    ylim(ax,[-1.1 1.1]);
    grid(ax,'on');
    box(ax,'on');

    ylabel(ax,'Ictal SOZ-Net Flow Association (r_{PB})', ...
        'Interpreter','tex','FontSize',fontSize-3);

    title(ax,titleText,'FontSize',fontSize+1,'FontWeight','bold');
    hold(ax,'off');
end

function [h,R,P] = plotCorrelationPanel( ...
        ax,xData,yData,algColors,xText,yText,xLimits,yLimits,fontSize)

    xData = xData(:);
    yData = yData(:);

    assert(numel(xData)==numel(yData) && ...
        all(isfinite(xData)) && all(isfinite(yData)), ...
        'Correlation vectors must be finite and have equal lengths.');

    assert(std(xData)>0 && std(yData)>0, ...
        'Pearson correlation is undefined for constant values.');

    % Every method is included, regardless of display limits.
    [R,P] = corr(xData,yData,'Type','Pearson');

    hold(ax,'on');
    grid(ax,'on');
    box(ax,'on');

    model = fitlm(xData,yData);
    xFit = linspace(min(xData),max(xData),200)';

    [yFit,ci] = predict(model,xFit, ...
        'Alpha',0.05,'Prediction','curve');

    patch(ax,[xFit;flipud(xFit)], ...
        [ci(:,1);flipud(ci(:,2))],[0.55 0.55 0.55], ...
        'FaceAlpha',0.22,'EdgeColor','none', ...
        'HandleVisibility','off');

    plot(ax,xFit,yFit,'k--','LineWidth',2, ...
        'HandleVisibility','off');

    h = gobjects(numel(xData),1);

    for a = 1:numel(xData)
        h(a) = scatter(ax,xData(a),yData(a),75,algColors(a,:), ...
            'filled','MarkerEdgeColor','k','LineWidth',0.8);
    end

    xlabel(ax,xText,'Interpreter','tex', ...
        'FontSize',fontSize-3,'FontWeight','bold');

    ylabel(ax,yText,'Interpreter','tex', ...
        'FontSize',fontSize-3,'FontWeight','bold');

    title(ax,sprintf( ...
        'Pearson Correlation (r = %.3f, p = %.4f)',R,P), ...
        'FontSize',fontSize+1,'FontWeight','bold');

    set(ax,'FontSize',fontSize-2,'FontWeight','bold', ...
        'LineWidth',1.2,'TickDir','in', ...
        'GridAlpha',0.18,'Layer','top');

    xlim(ax,xLimits);
    ylim(ax,yLimits);
    hold(ax,'off');
end

function addPanelLabel(ax,labelText)

    text(ax,-0.065,1.04,labelText, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'FontSize',15,'FontWeight','bold','Clipping','off');
end

function Results = runCohortLOPO( ...
        patientList,featureFolder,algNames,classes,numNeighbors,cohortName)

    nPatient = numel(patientList);
    nAlg = numel(algNames);

    if ~iscell(featureFolder)
        featureFolder = repmat({featureFolder},1,nPatient);
    end

    assert(numel(featureFolder)==nPatient, ...
        'Feature-folder and patient counts do not match.');

    AccuracyNZ = nan(nPatient,nAlg);
    AccuracySZ = nan(nPatient,nAlg);
    AccuracyMean = nan(nPatient,nAlg);
    AccuracyOverall = nan(nPatient,nAlg);
    CostValue = nan(nPatient,nAlg);
    TrainNZCount = nan(nPatient,nAlg);
    TrainSZCount = nan(nPatient,nAlg);
    TestNZCount = nan(nPatient,nAlg);
    TestSZCount = nan(nPatient,nAlg);

    % Cache only raw prepared data.
    % Imputation and standardisation remain fold-specific.
    Xcache = cell(nPatient,nAlg);
    Ycache = cell(nPatient,nAlg);

    fprintf('\nLoading graph features for %s...\n',cohortName);

    for p = 1:nPatient
        file = fullfile(featureFolder{p}, ...
            [patientList{p} '_Features.mat']);

        for a = 1:nAlg
            [Xcache{p,a},Ycache{p,a}] = ...
                loadPatientFeature(file,patientList{p},algNames{a});
        end
    end

    for fold = 1:nPatient
        trainIndices = setdiff(1:nPatient,fold);
        testPatientID = patientList{fold};

        fprintf('\n%s LOPO fold %d/%d | %s\n', ...
            cohortName,fold,nPatient,testPatientID);

        for a = 1:nAlg
            algorithmName = algNames{a};

            Xtrain = vertcat(Xcache{trainIndices,a});
            ytrain = vertcat(Ycache{trainIndices,a});

            assert(~isempty(Xtrain) && ...
                size(Xtrain,1)==numel(ytrain), ...
                'Invalid training data: fold %d, %s.',fold,algorithmName);

            assert(size(Xtrain,2)==30, ...
                'Expected 30 training features.');

            assert(size(Xtrain,1)>=numNeighbors, ...
                'Training sample count is smaller than K.');

            nNZ = sum(ytrain==0);
            nSZ = sum(ytrain==1);

            assert(nNZ>0 && nSZ>0, ...
                'Training data require both NZ and SOZ classes.');

            TrainNZCount(fold,a) = nNZ;
            TrainSZCount(fold,a) = nSZ;

            %% Training-only median imputation

            nFeatures = size(Xtrain,2);
            trainingMedian = nan(1,nFeatures);

            for f = 1:nFeatures
                valid = isfinite(Xtrain(:,f));

                assert(any(valid), ...
                    'Entirely invalid training feature %d: fold %d, %s.', ...
                    f,fold,algorithmName);

                trainingMedian(f) = median(Xtrain(valid,f));
                Xtrain(~valid,f) = trainingMedian(f);
            end

            assert(all(isfinite(Xtrain),'all'), ...
                'Training data contain nonfinite values after imputation.');

            %% Dynamic cost and KNN

            dynamicCost = nNZ/nSZ;
            Cost = [0 1;dynamicCost 0];
            CostValue(fold,a) = dynamicCost;

            model = fitcknn(Xtrain,ytrain, ...
                'NumNeighbors',numNeighbors, ...
                'Distance','euclidean', ...
                'Standardize',true, ...
                'ClassNames',classes, ...
                'Cost',Cost);

            %% Left-out patient

            Xtest = Xcache{fold,a};
            ytest = Ycache{fold,a};

            assert(size(Xtest,2)==nFeatures, ...
                'Training/test feature count mismatch.');

            for f = 1:nFeatures
                invalid = ~isfinite(Xtest(:,f));
                Xtest(invalid,f) = trainingMedian(f);
            end

            assert(all(isfinite(Xtest),'all'), ...
                'Test data contain nonfinite values after imputation.');

            nz = ytest==0;
            soz = ytest==1;

            assert(any(nz) && any(soz), ...
                'Test patient %s requires both classes for %s.', ...
                testPatientID,algorithmName);

            TestNZCount(fold,a) = sum(nz);
            TestSZCount(fold,a) = sum(soz);

            predicted = predict(model,Xtest);

            AccuracyNZ(fold,a) = mean(predicted(nz)==0);
            AccuracySZ(fold,a) = mean(predicted(soz)==1);

            AccuracyMean(fold,a) = ...
                0.5*(AccuracyNZ(fold,a)+AccuracySZ(fold,a));

            AccuracyOverall(fold,a) = mean(predicted==ytest);

            fprintf([ ...
                '%-6s | Train NZ=%4d SOZ=%3d | Cost=%.3f | ' ...
                'NZ=%.3f SOZ=%.3f | Balanced=%.3f Overall=%.3f\n'], ...
                algorithmName,nNZ,nSZ,dynamicCost, ...
                AccuracyNZ(fold,a),AccuracySZ(fold,a), ...
                AccuracyMean(fold,a),AccuracyOverall(fold,a));
        end
    end

    assert(all(isfinite(AccuracyMean),'all'), ...
        'At least one patient-method accuracy is invalid.');

    Results = struct();
    Results.AccuracyNZ = AccuracyNZ;
    Results.AccuracySZ = AccuracySZ;
    Results.AccuracyMean = AccuracyMean;
    Results.AccuracyOverall = AccuracyOverall;
    Results.MedianAccuracy = median(AccuracyMean,1);
    Results.MeanAccuracy = mean(AccuracyMean,1);
    Results.StandardDeviationAccuracy = std(AccuracyMean,0,1);
    Results.Q1Accuracy = prctile(AccuracyMean,25,1);
    Results.Q3Accuracy = prctile(AccuracyMean,75,1);
    Results.CostValue = CostValue;
    Results.TrainNZCount = TrainNZCount;
    Results.TrainSZCount = TrainSZCount;
    Results.TestNZCount = TestNZCount;
    Results.TestSZCount = TestSZCount;
    Results.FoldID = (1:nPatient)';
    Results.PatientList = patientList;
end

function [X,y] = loadPatientFeature(file,patientID,algorithmName)

    assert(isfile(file),'Feature file not found: %s',file);

    D = load(file,'Label',algorithmName);

    assert(isfield(D,'Label') && isfield(D,algorithmName), ...
        '%s requires Label and %s.',patientID,algorithmName);

    y = double(D.Label(:));
    X = double(D.(algorithmName));

    if size(X,1)==numel(y)
        % Already channels by features.
    elseif size(X,2)==numel(y)
        X = X';
    else
        error('Feature/label size mismatch: %s, %s.', ...
            patientID,algorithmName);
    end

    assert(size(X,2)==30, ...
        'Expected 30 features: %s, %s.',patientID,algorithmName);

    X(~isfinite(X)) = NaN;

    % Preserve the original graph-feature label handling.
    keep = isfinite(y) & ismember(y,[0 1]);
    X = X(keep,:);
    y = y(keep);

    keep = any(isfinite(X),2);
    X = X(keep,:);
    y = y(keep);

    assert(~isempty(X) && size(X,1)==numel(y), ...
        'No valid prepared features: %s, %s.',patientID,algorithmName);
end

function printAccuracySummary(Results,algNames,cohortName)

    fprintf('\n%s LOPO KNN balanced accuracy:\n',cohortName);

    for a = 1:numel(algNames)
        fprintf([ ...
            '%-6s | Median=%.4f | Mean=%.4f | SD=%.4f | ' ...
            'IQR=[%.4f, %.4f]\n'], ...
            algNames{a},Results.MedianAccuracy(a), ...
            Results.MeanAccuracy(a), ...
            Results.StandardDeviationAccuracy(a), ...
            Results.Q1Accuracy(a),Results.Q3Accuracy(a));
    end
end

function result = compareFamilies(metric, frequency, information, rScale)

    difference = information - frequency;
    n = numel(difference);
    sdDifference = std(difference);

    assert(n >= 2 && all(isfinite(difference)) && sdDifference > 0, ...
        'The paired differences must be finite and variable for %s.', ...
        char(metric));

    [~, p, ci, stats] = ttest(difference, 0, ...
        'Tail', 'both', 'Alpha', 0.05);

    meanDifference = mean(difference);
    cohensDz = meanDifference / sdDifference;

    [bf10, bf01] = jzsPairedBF(stats.tstat, n, rScale);

    result = table(metric, n, mean(frequency), mean(information), ...
        meanDifference, ci(1), ci(2), stats.tstat, stats.df, p, ...
        cohensDz, bf10, bf01, ...
        'VariableNames', {'Metric','NPairs','FrequencyMean', ...
        'InformationMean','MeanDiff','CI95Low','CI95High','t','df', ...
        'pTwoSided','CohensDz','BF10','BF01'});
end

function [bf10, bf01] = jzsPairedBF(tValue, n, rScale)

    % A paired JZS test is a one-sample JZS test on paired differences.
    % Write the inverse-chi-square mixture as g = rScale^2 / z^2,
    % where z is half-normal. Under g, the t scale is sqrt(1 + n*g).
    df = n - 1;
    a = tValue^2 / df;
    priorScale = sqrt(n) * rScale;

    % Divide the integrand by its maximum likelihood ratio for stability.
    peakInvScaleSquared = 1 / max(1, tValue^2);
    peakLogRatio = 0.5 * log(peakInvScaleSquared) + ...
        (n/2) * (log1p(a) - log1p(a * peakInvScaleSquared));

    invScale = @(z) z ./ hypot(z, priorScale);

    logRatio = @(z) log(invScale(z)) + ...
        (n/2) .* (log1p(a) - log1p(a .* invScale(z).^2));

    integrand = @(z) sqrt(2/pi) .* ...
        exp(-0.5 .* z.^2 + logRatio(z) - peakLogRatio);

    scaledBF = integral(integrand, 0, Inf, ...
        'RelTol', 1e-9, 'AbsTol', 0);

    logBF10 = peakLogRatio + log(scaledBF);
    bf10 = exp(logBF10);
    bf01 = exp(-logBF10);
end
