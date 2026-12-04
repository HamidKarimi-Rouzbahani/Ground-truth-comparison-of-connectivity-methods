%% Combined HUP and Mater patient-level LOPO KNN
% Panel C: bottom/left ticks only, with a complete rectangular frame.
% Category comparison: stratified patient bootstrap of fixed LOPO accuracies.
% No output files are saved.

clc;
clear;
close all force;
plotedit off;

%% Settings
algNames = {'GC','PDC','DTF','PSI','DC','GD', ...
    'IGCI','CDS','RECI','ANM','CCE','DI','LMFIT'};
nAlg = numel(algNames);
classes = [0 1];
numNeighbors = 10;

HUPFeatureFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Graph';
MaterFeatureFolder = ...
    'G:\SEEG_reference\Code\Features\Mater_Features_Graph';

assert(isfolder(HUPFeatureFolder), ...
    'HUP feature folder does not exist: %s',HUPFeatureFolder);
assert(isfolder(MaterFeatureFolder), ...
    'Mater feature folder does not exist: %s',MaterFeatureFolder);

rng(1);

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

MaterList = {'Mater4023482','Mater4017651','Mater3952759', ...
    'Mater3781620','Mater3873552','Mater3647072','Mater1146860', ...
    'Mater1106636','Mater1077974','Mater3067071'};

fprintf('\nHUP patients: %d\nMater patients: %d\n', ...
    numel(HUPList),numel(MaterList));
fprintf('Algorithms: %d; KNN neighbours: %d\n',nAlg,numNeighbors);

validateCohortFiles(HUPList,HUPFeatureFolder,algNames);
validateCohortFiles(MaterList,MaterFeatureFolder,algNames);

%% Separate-cohort analyses
HUPResults = runCohortLOPO(HUPList,HUPFeatureFolder, ...
    algNames,classes,numNeighbors,'HUP');

MaterResults = runCohortLOPO(MaterList,MaterFeatureFolder, ...
    algNames,classes,numNeighbors,'Mater');

printAccuracySummary(HUPResults,algNames,'HUP');
printAccuracySummary(MaterResults,algNames,'Mater');

%% Combined-cohort analysis for Panel C
CombinedList = [HUPList MaterList];
CombinedFolders = [ ...
    repmat({HUPFeatureFolder},1,numel(HUPList)), ...
    repmat({MaterFeatureFolder},1,numel(MaterList))];

CombinedResults = runCohortLOPO(CombinedList,CombinedFolders, ...
    algNames,classes,numNeighbors,'Combined HUP and Mater');

AccuracyMean66 = CombinedResults.AccuracyMean;

[Raccuracy,PaccuracyRaw] = corr(AccuracyMean66, ...
    'Type','Pearson','Rows','complete');

pValueMethod = 'fdr';
significanceThreshold = 0.05;

PaccuracyRawPlot = PaccuracyRaw;
PaccuracyRawPlot(1:nAlg+1:end) = NaN;
PaccuracyFDR = correctCorrelationPvalues(PaccuracyRaw,'fdr');
PaccuracyBonferroni = ...
    correctCorrelationPvalues(PaccuracyRaw,'bonferroni');

switch lower(pValueMethod)
    case 'raw'
        PaccuracySelected = PaccuracyRawPlot;
        methodDisplayName = 'Raw p-value';
    case 'fdr'
        PaccuracySelected = PaccuracyFDR;
        methodDisplayName = 'Benjamini-Hochberg FDR-adjusted p-value';
    case 'bonferroni'
        PaccuracySelected = PaccuracyBonferroni;
        methodDisplayName = 'Bonferroni-adjusted p-value';
    otherwise
        error('Unknown p-value method.');
end

%% Category comparison requested for the manuscript
% Use each unique within-category pair once.
% Means below are arithmetic means of Pearson r, not Fisher-z means.
% The bootstrap preserves the HUP/Mater sample sizes and resamples all
% algorithm columns together for each selected patient.
%
% Inference is conditional on the computed LOPO accuracy matrix:
% models are not refitted inside bootstrap samples.

cohortID = [ones(numel(HUPList),1); ...
    2*ones(numel(MaterList),1)];

nBootstrap = 20000;
CategoryStats = compareCategories(AccuracyMean66,cohortID, ...
    algNames,nBootstrap);

%% LMFIT correlations: report actual results rather than fixed exceptions
lmfitIndex = find(strcmp(algNames,'LMFIT'));
otherIndices = setdiff(1:nAlg,lmfitIndex,'stable');

LMFITTable = table( ...
    string(algNames(otherIndices))', ...
    Raccuracy(otherIndices,lmfitIndex), ...
    PaccuracyRaw(otherIndices,lmfitIndex), ...
    PaccuracyFDR(otherIndices,lmfitIndex), ...
    'VariableNames',{'Method','Pearson_r','Raw_p','FDR_p'});

fprintf('\nLMFIT correlations:\n');
disp(LMFITTable);

rLM = Raccuracy(lmfitIndex,otherIndices);
pLM = PaccuracyFDR(lmfitIndex,otherIndices);
sigLM = isfinite(pLM) & pLM < significanceThreshold;

positiveMethods = joinMethodNames( ...
    algNames(otherIndices(sigLM & rLM > 0)));
negativeMethods = joinMethodNames( ...
    algNames(otherIndices(sigLM & rLM < 0)));
nonsignificantMethods = joinMethodNames( ...
    algNames(otherIndices(~sigLM)));

fprintf('\n========== MANUSCRIPT FILL-IN VALUES ==========\n');
fprintf('[INFO_MEAN_R] = %.4f\n',CategoryStats.InfoMeanR);
fprintf('[FREQ_MEAN_R] = %.4f\n',CategoryStats.FreqMeanR);
fprintf('[DELTA_MEAN_R] = %.4f\n',CategoryStats.Difference);
fprintf('[CATEGORY_P] = %.6g\n',CategoryStats.P);
fprintf('[LMFIT_POSITIVE_METHODS] = %s\n',positiveMethods);
fprintf('[LMFIT_NEGATIVE_METHODS] = %s\n',negativeMethods);
fprintf('[LMFIT_NONSIGNIFICANT_METHODS] = %s\n', ...
    nonsignificantMethods);

if CategoryStats.P < 0.05
    fprintf('Category comparison: significant at alpha = 0.05.\n');
else
    fprintf(['Category comparison: not significant at alpha = 0.05.\n' ...
        'Use "numerically higher" if the observed difference is positive.\n']);
end
fprintf('==============================================\n');

%% Colours
blueGreen = [zeros(6,1),linspace(0.3,0.8,6)', ...
    linspace(0.8,0.2,6)'];
redYellow = [linspace(0.8,1,6)',linspace(0,0.9,6)',zeros(6,1)];
algColors = [blueGreen;redYellow;0.6 0.2 0.8];

%% Combined figure
fig = figure('Color','w','Units','pixels', ...
    'Position',[80 20 1200 1900],'ToolBar','none');
layout = tiledlayout(fig,5,1, ...
    'TileSpacing','tight','Padding','tight');

ax1 = nexttile(layout,1);
plotCohortAccuracy(ax1,HUPResults.AccuracyMean, ...
    algNames,algColors,'Real Human Data - HUP Dataset');
addPanelLabel(ax1,'(A)');

ax2 = nexttile(layout,2);
plotCohortAccuracy(ax2,MaterResults.AccuracyMean, ...
    algNames,algColors,'Real Human Data - Mater Dataset');
addPanelLabel(ax2,'(B)');

ax3 = nexttile(layout,3,[3 1]);
plotAlgorithmRMatrixWithStars(ax3,Raccuracy,PaccuracySelected, ...
    algNames,'Pearson Correlation of 13 Directed Connectivity Methods', ...
    methodDisplayName,significanceThreshold);
addPanelLabel(ax3,'(C)');

drawnow;
plotedit(fig,'off');

%% Local functions
function validateCohortFiles(patientList,folder,algNames)
    for k = 1:numel(patientList)
        patientID = patientList{k};
        file = fullfile(folder,[patientID '_Features.mat']);
        assert(isfile(file),'Feature file not found: %s',file);

        vars = whos('-file',file);
        names = {vars.name};
        assert(ismember('Label',names), ...
            '%s does not contain Label.',patientID);
        missing = algNames(~ismember(algNames,names));
        assert(isempty(missing),'%s is missing: %s', ...
            patientID,strjoin(missing,', '));

        for a = 1:numel(algNames)
            [~,y] = loadPatientFeature(file,patientID,algNames{a});
            assert(any(y==0) && any(y==1), ...
                '%s %s does not retain both classes.', ...
                patientID,algNames{a});
        end
        fprintf('Validated %d/%d: %s\n', ...
            k,numel(patientList),patientID);
    end
end

function Results = runCohortLOPO(patientList,folders, ...
        algNames,classes,numNeighbors,cohortName)

    np = numel(patientList);
    na = numel(algNames);
    if ~iscell(folders)
        folders = repmat({folders},1,np);
    end
    assert(numel(folders)==np,'Folder/patient count mismatch.');

    AccuracyNZ = nan(np,na);
    AccuracySZ = nan(np,na);
    AccuracyMean = nan(np,na);
    AccuracyOverall = nan(np,na);
    CostValue = nan(np,na);
    TrainNZCount = nan(np,na);
    TrainSZCount = nan(np,na);
    TestNZCount = nan(np,na);
    TestSZCount = nan(np,na);

    for fold = 1:np
        trainIDs = setdiff(1:np,fold);
        fprintf('\n%s fold %d/%d: %s\n', ...
            cohortName,fold,np,patientList{fold});

        for a = 1:na
            name = algNames{a};
            featureCells = cell(numel(trainIDs),1);
            labelCells = cell(numel(trainIDs),1);

            for t = 1:numel(trainIDs)
                idx = trainIDs(t);
                file = fullfile(folders{idx}, ...
                    [patientList{idx} '_Features.mat']);
                [featureCells{t},labelCells{t}] = ...
                    loadPatientFeature(file,patientList{idx},name);
            end

            Xtrain = vertcat(featureCells{:});
            ytrain = vertcat(labelCells{:});
            assert(size(Xtrain,1)>=numNeighbors, ...
                'Training sample count is smaller than K.');

            nNZ = sum(ytrain==0);
            nSZ = sum(ytrain==1);
            assert(nNZ>0 && nSZ>0,'Training data need both classes.');
            TrainNZCount(fold,a) = nNZ;
            TrainSZCount(fold,a) = nSZ;

            trainingMedian = nan(1,size(Xtrain,2));
            for f = 1:size(Xtrain,2)
                valid = isfinite(Xtrain(:,f));
                assert(any(valid), ...
                    'Training feature %d is entirely invalid.',f);
                trainingMedian(f) = median(Xtrain(valid,f));
                Xtrain(~valid,f) = trainingMedian(f);
            end

            dynamicCost = nNZ/nSZ;
            CostValue(fold,a) = dynamicCost;

            model = fitcknn(Xtrain,ytrain, ...
                'NumNeighbors',numNeighbors, ...
                'Distance','euclidean','Standardize',true, ...
                'ClassNames',classes,'Cost',[0 1;dynamicCost 0]);

            file = fullfile(folders{fold}, ...
                [patientList{fold} '_Features.mat']);
            [Xtest,ytest] = ...
                loadPatientFeature(file,patientList{fold},name);

            for f = 1:size(Xtest,2)
                invalid = ~isfinite(Xtest(:,f));
                Xtest(invalid,f) = trainingMedian(f);
            end

            nz = ytest==0;
            sz = ytest==1;
            assert(any(nz) && any(sz),'Test patient needs both classes.');
            TestNZCount(fold,a) = sum(nz);
            TestSZCount(fold,a) = sum(sz);

            predicted = predict(model,Xtest);
            AccuracyNZ(fold,a) = mean(predicted(nz)==0);
            AccuracySZ(fold,a) = mean(predicted(sz)==1);
            AccuracyMean(fold,a) = ...
                mean([AccuracyNZ(fold,a),AccuracySZ(fold,a)]);
            AccuracyOverall(fold,a) = mean(predicted==ytest);

            fprintf('%-6s | Balanced = %.4f | Overall = %.4f\n', ...
                name,AccuracyMean(fold,a),AccuracyOverall(fold,a));
        end
    end

    assert(all(isfinite(AccuracyMean),'all'), ...
        'Invalid balanced accuracy values.');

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
    Results.FoldID = (1:np)';
    Results.PatientList = patientList;
end

function [X,y] = loadPatientFeature(file,patientID,name)
    assert(isfile(file),'Feature file not found: %s',file);
    D = load(file,'Label',name);
    assert(isfield(D,'Label') && isfield(D,name), ...
        'Missing variables for %s %s.',patientID,name);

    y = double(D.Label(:));
    X = double(D.(name));

    if size(X,1)==numel(y)
        % Already channels by features.
    elseif size(X,2)==numel(y)
        X = X';
    else
        error('Feature/label size mismatch: %s %s.',patientID,name);
    end
    assert(size(X,2)==30,'Expected 30 features: %s %s.',patientID,name);

    X(~isfinite(X)) = NaN;
    keep = isfinite(y) & ismember(y,[0 1]);
    X = X(keep,:);
    y = y(keep);
    keep = any(isfinite(X),2);
    X = X(keep,:);
    y = y(keep);
    assert(~isempty(X),'No valid channels: %s %s.',patientID,name);
end

function printAccuracySummary(R,names,cohort)
    fprintf('\n%s balanced accuracy summary:\n',cohort);
    for a = 1:numel(names)
        fprintf(['%-6s | Median %.4f | Mean %.4f | SD %.4f | ' ...
            'IQR [%.4f, %.4f]\n'],names{a},R.MedianAccuracy(a), ...
            R.MeanAccuracy(a),R.StandardDeviationAccuracy(a), ...
            R.Q1Accuracy(a),R.Q3Accuracy(a));
    end
end

function S = compareCategories(X,cohortID,names,B)
    assert(all(isfinite(X),'all'), ...
        'Category comparison requires finite accuracy values.');

    freqNames = {'GC','PDC','DTF','PSI','DC','GD'};
    infoNames = {'IGCI','CDS','RECI','ANM','CCE','DI'};
    [okF,fi] = ismember(freqNames,names);
    [okI,ii] = ismember(infoNames,names);
    assert(all(okF) && all(okI),'Missing category methods.');

    mask = triu(true(6),1);
    R = corr(X,'Type','Pearson','Rows','complete');
    RF = R(fi,fi);
    RI = R(ii,ii);
    rf = RF(mask);
    ri = RI(mask);
    assert(all(isfinite([rf;ri])),'Undefined observed correlations.');

    S.FreqMeanR = mean(rf);
    S.InfoMeanR = mean(ri);
    S.Difference = S.InfoMeanR-S.FreqMeanR;

    [pairRow,pairColumn] = find(mask);
    freqPair = strings(15,1);
    infoPair = strings(15,1);
    for k = 1:15
        freqPair(k) = string(freqNames{pairRow(k)}) + "-" + ...
            string(freqNames{pairColumn(k)});
        infoPair(k) = string(infoNames{pairRow(k)}) + "-" + ...
            string(infoNames{pairColumn(k)});
    end

    fprintf('\nUnique within-category correlations:\n');
    disp(table(freqPair,rf,infoPair,ri, ...
        'VariableNames',{'Frequency_pair','Frequency_r', ...
        'Information_pair','Information_r'}));

    % Use a local random stream so plotting jitter is unaffected.
    stream = RandStream('mt19937ar','Seed',20261105);
    groups = unique(cohortID);
    groupRows = cell(numel(groups),1);
    for g = 1:numel(groups)
        groupRows{g} = find(cohortID==groups(g));
    end

    bootDifference = nan(B,1);
    validB = 0;
    attempts = 0;

    fprintf('Running %d stratified patient bootstrap samples...\n',B);
    while validB < B && attempts < 2*B
        attempts = attempts+1;
        sampled = zeros(size(X,1),1);
        startIndex = 1;
        for g = 1:numel(groups)
            rows = groupRows{g};
            ng = numel(rows);
            chosen = rows(randi(stream,ng,ng,1));
            sampled(startIndex:startIndex+ng-1) = chosen;
            startIndex = startIndex+ng;
        end

        RB = corr(X(sampled,:),'Type','Pearson','Rows','complete');
        F = RB(fi,fi);
        I = RB(ii,ii);
        current = mean(I(mask))-mean(F(mask));

        if isfinite(current)
            validB = validB+1;
            bootDifference(validB) = current;
        end
    end
    assert(validB==B,'Too many undefined bootstrap correlations.');

    % Centered bootstrap null approximation for a two-sided test.
    centeredDifference = bootDifference-S.Difference;
    S.P = (1+sum(abs(centeredDifference)>=abs(S.Difference)))/(B+1);

    % Basic bootstrap confidence interval, corresponding to centered errors.
    quantiles = prctile(centeredDifference,[2.5 97.5]);
    S.CI95 = [S.Difference-quantiles(2), ...
        S.Difference-quantiles(1)];
    S.BootstrapDifference = bootDifference;
    S.NumberOfBootstrapSamples = B;
    S.FrequencyCorrelations = rf;
    S.InformationCorrelations = ri;

    fprintf('\nCategory comparison summary:\n');
    fprintf('Frequency-domain unique pairs: %d\n',numel(rf));
    fprintf('Information-theoretic unique pairs: %d\n',numel(ri));
    fprintf('Frequency-domain mean r: %.6f\n',S.FreqMeanR);
    fprintf('Information-theoretic mean r: %.6f\n',S.InfoMeanR);
    fprintf('Mean r difference (information - frequency): %.6f\n', ...
        S.Difference);
    fprintf('Basic bootstrap 95%% CI: [%.6f, %.6f]\n',S.CI95);
    fprintf('Two-sided centered-bootstrap p: %.6g\n',S.P);
    fprintf('Positive correlations: frequency %d/15; information %d/15\n', ...
        sum(rf>0),sum(ri>0));
    fprintf(['Bootstrap conditions on fixed LOPO accuracies; ' ...
        'models are not refitted.\n']);
end

function s = joinMethodNames(names)
    if isempty(names)
        s = 'none';
    else
        s = strjoin(names,', ');
    end
end

function plotCohortAccuracy(ax,X,names,colors,ttl)
    n = numel(names);
    hold(ax,'on');
    grid(ax,'on');
    box(ax,'on');

    for a = 1:n
        values = X(:,a);
        values = values(isfinite(values));
        boxchart(ax,a*ones(size(values)),values, ...
            'BoxFaceColor',colors(a,:),'MarkerStyle','none', ...
            'BoxWidth',0.45,'LineWidth',1.2);
        jitter = 0.12*(rand(size(values))-0.5);
        scatter(ax,a+jitter,values,35,colors(a,:),'filled', ...
            'MarkerFaceAlpha',0.75,'MarkerEdgeColor',[0.2 0.2 0.2], ...
            'LineWidth',0.25);
    end

    for a = 1:n-1
        if ismember(a,[6 12])
            width = 3;
            alpha = 1;
        else
            width = 1.5;
            alpha = 0.5;
        end
        xline(ax,a+0.5,'--k','LineWidth',width,'Alpha',alpha);
    end
    yline(ax,0.5,':','LineWidth',1.2,'Color',[0.35 0.35 0.35]);

    set(ax,'XTick',1:n,'XTickLabel',names,'YTick',0.2:0.1:1, ...
        'FontSize',11,'FontWeight','bold','LineWidth',1.5, ...
        'TickDir','in','GridAlpha',0.15,'Layer','top');
    xtickangle(ax,0);
    ylabel(ax,'Accuracy','FontSize',12,'FontWeight','bold');
    ylim(ax,[0.2 1]);
    xlim(ax,[0.4 n+0.6]);
    title(ax,ttl,'FontSize',16,'FontWeight','bold');
end

function addPanelLabel(ax,label)
    text(ax,-0.045,1.04,label,'Units','normalized', ...
        'HorizontalAlignment','left','VerticalAlignment','bottom', ...
        'FontSize',9,'FontWeight','bold','Clipping','off');
end

function C = correctCorrelationPvalues(P,method)
    n = size(P,1);
    mask = triu(true(n),1);
    p = P(mask);
    valid = isfinite(p);
    q = nan(size(p));

    switch lower(method)
        case 'fdr'
            q(valid) = benjaminiHochbergFDR(p(valid));
        case 'bonferroni'
            q(valid) = min(p(valid)*sum(valid),1);
        otherwise
            error('Unknown correction method.');
    end

    C = nan(n);
    C(mask) = q;
    [r,c] = find(mask);
    for k = 1:numel(q)
        C(c(k),r(k)) = q(k);
    end
end

function q = benjaminiHochbergFDR(p)
    originalSize = size(p);
    p = p(:);
    m = numel(p);
    if m==0
        q = reshape(p,originalSize);
        return;
    end
    [sorted,index] = sort(p);
    adjusted = sorted.*m./(1:m)';
    for k = m-1:-1:1
        adjusted(k) = min(adjusted(k),adjusted(k+1));
    end
    q = nan(m,1);
    q(index) = min(adjusted,1);
    q = reshape(q,originalSize);
end

function plotAlgorithmRMatrixWithStars(ax,R,P,names,ttl,method,threshold)
    n = numel(names);
    data = R;
    data(1:n+1:end) = NaN;
    h = imagesc(ax,data,[-1 1]);
    h.AlphaData = isfinite(data);
    axis(ax,'square');
    colormap(ax,bwr65(256));

    cb = colorbar(ax);
    cb.FontSize = 11;
    cb.FontWeight = 'bold';
    cb.Ticks = -1:0.25:1;

    % Box off removes the mirrored top/right ticks.
    % Top/right frame lines are drawn explicitly below.
    set(ax,'Color','w','YDir','normal', ...
        'XTick',1:n,'YTick',1:n, ...
        'XTickLabel',names,'YTickLabel',names, ...
        'XAxisLocation','bottom','YAxisLocation','left', ...
        'FontSize',11,'FontWeight','bold','LineWidth',1.3, ...
        'TickDir','out','Layer','top','Box','off');
    xtickangle(ax,0);
    xlim(ax,[0.5 n+0.5]);
    ylim(ax,[0.5 n+0.5]);
    title(ax,ttl,'FontSize',14,'FontWeight','bold');
    hold(ax,'on');

    for q = 0.5:1:n+0.5
        xline(ax,q,'Color',[0.82 0.82 0.82],'LineWidth',0.7);
        yline(ax,q,'Color',[0.82 0.82 0.82],'LineWidth',0.7);
    end

    for boundary = [6.5 12.5]
        xline(ax,boundary,'k--','LineWidth',3,'Alpha',1);
        yline(ax,boundary,'k--','LineWidth',3,'Alpha',1);
    end

    % Complete the frame without introducing top/right tick marks.
    line(ax,[0.5 n+0.5],[n+0.5 n+0.5], ...
        'Color',ax.XColor,'LineWidth',1.3,'Clipping','off');
    line(ax,[n+0.5 n+0.5],[0.5 n+0.5], ...
        'Color',ax.YColor,'LineWidth',1.3,'Clipping','off');

    for i = 1:n
        for j = 1:n
            if i==j || ~isfinite(R(i,j))
                continue;
            end
            if isfinite(P(i,j)) && P(i,j)<threshold
                label = sprintf('%.2f*',R(i,j));
            else
                label = sprintf('%.2f',R(i,j));
            end
            if abs(R(i,j))>=0.55
                color = 'w';
            else
                color = 'k';
            end
            text(ax,j,i,label,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','FontSize',12, ...
                'FontWeight','bold','Color',color);
        end
    end

    text(ax,0.5,-0.13,sprintf('* %s < %.2f',method,threshold), ...
        'Units','normalized','HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontSize',11,'FontWeight','bold', ...
        'Clipping','off');
    hold(ax,'off');
end

function map = bwr65(n)
    n1 = floor(n/2);
    n2 = n-n1;
    blue = [0.05 0.25 0.85];
    white = [1 1 1];
    red = [0.85 0.10 0.10];
    lower = zeros(n1,3);
    upper = zeros(n2,3);
    for c = 1:3
        lower(:,c) = linspace(blue(c),white(c),n1)';
        upper(:,c) = linspace(white(c),red(c),n2)';
    end
    map = [lower;upper];
end