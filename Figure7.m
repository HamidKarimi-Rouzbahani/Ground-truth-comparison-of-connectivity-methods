clc;
clear;
close all;

%% ========================= Configuration =========================

% NOTE: The Simulation and Mater folders were both supplied as the same
% path. Change simulationFolder here only if that was a typing error.
simulationFolder = 'G:\SEEG_reference\Code\Features\Simulation_Features_Graph';
materFolder       = 'G:\SEEG_reference\Code\Features\Mater_Features_Graph';
hupFolder         = 'G:\SEEG_reference\Code\Features\HUP_Features_Graph';

algList = {'GC','DTF','PDC','PSI','DC','GD', ...
           'IGCI','CDS','RECI','ANM','CCE','DI','LMFIT'};
bands = {'Delta','Theta','Alpha','Beta','Gamma','Broad'};

nAlg = numel(algList);
nBand = numel(bands);
nGraphParam = 5;
nTotalFeature = nBand*nGraphParam;

noiseTag = '100db';
nRepNoisy = 10;
matFileTplRaw = 'Data2%s_AllFeature_%s.mat';
matFileTplNoisy = 'Data2%s_AllFeature_%sR%d.mat';

numNeighbors = 10;
classes = [0 1];                 % NZ = 0, SZ = 1
BF_cap = 1e300;
rng(1);

assert(isfolder(simulationFolder),'Simulation folder not found:\n%s',simulationFolder);
assert(isfolder(materFolder),'Mater folder not found:\n%s',materFolder);
assert(isfolder(hupFolder),'HUP folder not found:\n%s',hupFolder);

%% ========================= Patient lists =========================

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

MaterList = { ...
    'Mater4023482','Mater4017651','Mater3952759','Mater3781620', ...
    'Mater3873552','Mater3647072','Mater1146860','Mater1106636', ...
    'Mater1077974','Mater3067071'};

nHUP = numel(HUPList);
nMater = numel(MaterList);
assert(nHUP == 56,'HUPList contains %d patients instead of 56.',nHUP);
assert(nMater == 10,'MaterList contains %d patients instead of 10.',nMater);

patientList = [HUPList MaterList];
datasetLabel = [repmat({'HUP'},1,nHUP),repmat({'Mater'},1,nMater)];
nPatient = numel(patientList);
assert(nPatient == 66,'Combined list contains %d patients instead of 66.',nPatient);

%% ================= Simulation: detect class indices =================

N3 = [];
for a = 1:nAlg
    fileName = fullfile(simulationFolder, ...
        sprintf(matFileTplNoisy,algList{a},noiseTag,1));
    if ~isfile(fileName), continue; end
    S = load(fileName,'AllFeat');
    if isfield(S,'AllFeat')
        N3 = size(S.AllFeat,1);
        break;
    end
end

if isempty(N3)
    error('No valid simulation AllFeat file was found in:\n%s',simulationFolder);
end
if mod(N3,3) ~= 0
    error('Simulation AllFeat row count (%d) is not divisible by 3.',N3);
end

nPerClass = N3/3;
idxSZ = 1:nPerClass;
idxPZ = nPerClass + (1:nPerClass);
idxNZ = 2*nPerClass + (1:nPerClass);
idxNonSZ = [idxPZ idxNZ];

%% ========== Simulation channel-level LOO for first-row plot ==========

SimChannelACC = cell(nBand,nAlg);

for b = 1:nBand
    fprintf('\nSimulation channel-level LOO: %s\n',bands{b});
    for a = 1:nAlg
        accRep = nan(nRepNoisy,1);
        for r = 1:nRepNoisy
            fileName = fullfile(simulationFolder, ...
                sprintf(matFileTplNoisy,algList{a},noiseTag,r));
            if ~isfile(fileName), continue; end

            S = load(fileName,'AllFeat');
            if ~isfield(S,'AllFeat'), continue; end
            F = collapseToBandsKeepConditions(double(S.AllFeat),nBand);
            nCond = size(F,2)/nBand;
            cols = (b-1)*nCond + (1:nCond);
            Xall = F(:,cols);
            X = [Xall(idxSZ,:); Xall(idxNonSZ,:)];
            Y = [ones(numel(idxSZ),1); zeros(numel(idxNonSZ),1)];

            valid = all(isfinite(X),2) & isfinite(Y);
            X = X(valid,:);
            Y = Y(valid);
            if numel(Y) < 10, continue; end

            accRep(r) = channelLevelLOO(X,Y,numNeighbors,classes);
        end
        SimChannelACC{b,a} = accRep(isfinite(accRep));
    end
end

%% ===== Simulation patient-level LOO for lower-left BF matrix =====

SimPatientACC = nan(nRepNoisy,nAlg,nBand);

for b = 1:nBand
    fprintf('\nSimulation patient-level LOO: %s\n',bands{b});
    for a = 1:nAlg
        for testR = 1:nRepNoisy
            XtrainAll = [];
            YtrainAll = [];

            for trainR = setdiff(1:nRepNoisy,testR)
                fileName = fullfile(simulationFolder, ...
                    sprintf(matFileTplNoisy,algList{a},noiseTag,trainR));
                if ~isfile(fileName), continue; end
                S = load(fileName,'AllFeat');
                if ~isfield(S,'AllFeat'), continue; end

                F = collapseToBandsKeepConditions(double(S.AllFeat),nBand);
                nCond = size(F,2)/nBand;
                cols = (b-1)*nCond + (1:nCond);
                Xall = F(:,cols);
                X = [Xall(idxSZ,:); Xall(idxNZ,:)];
                Y = [ones(numel(idxSZ),1); zeros(numel(idxNZ),1)];
                valid = all(isfinite(X),2) & isfinite(Y);
                XtrainAll = [XtrainAll; X(valid,:)]; %#ok<AGROW>
                YtrainAll = [YtrainAll; Y(valid)]; %#ok<AGROW>
            end

            testFile = fullfile(simulationFolder, ...
                sprintf(matFileTplNoisy,algList{a},noiseTag,testR));
            if isempty(XtrainAll) || ~isfile(testFile), continue; end
            S = load(testFile,'AllFeat');
            if ~isfield(S,'AllFeat'), continue; end

            F = collapseToBandsKeepConditions(double(S.AllFeat),nBand);
            nCond = size(F,2)/nBand;
            cols = (b-1)*nCond + (1:nCond);
            Xall = F(:,cols);
            Xtest = [Xall(idxSZ,:); Xall(idxNZ,:)];
            Ytest = [ones(numel(idxSZ),1); zeros(numel(idxNZ),1)];
            valid = all(isfinite(Xtest),2) & isfinite(Ytest);
            Xtest = Xtest(valid,:);
            Ytest = Ytest(valid);
            if numel(Ytest) < 2, continue; end

            model = fitcknn(XtrainAll,YtrainAll, ...
                'NumNeighbors',numNeighbors,'Distance','euclidean', ...
                'Standardize',true);
            SimPatientACC(testR,a,b) = mean(predict(model,Xtest) == Ytest);
        end
    end
end

SimBandData = squeeze(mean(SimPatientACC,2,'omitnan'));
[SimBF,SimP,SimT] = computeBFMatrix(SimBandData,BF_cap); %#ok<NASGU>

%% ================= Clinical 66-patient LOO =================

% One clinical LOO run supplies both the second-row accuracy plot and the
% lower-right BF matrix.
ClinicalAccuracyNZ = nan(nPatient,nAlg,nBand);
ClinicalAccuracySZ = nan(nPatient,nAlg,nBand);
ClinicalBalancedACC = nan(nPatient,nAlg,nBand);
ClinicalOverallACC = nan(nPatient,nAlg,nBand);

fprintf('\nChecking all %d clinical feature files...\n',nPatient);
for p = 1:nPatient
    fileName = clinicalFile(patientList{p},datasetLabel{p},hupFolder,materFolder);
    validateClinicalFile(fileName,patientList{p},algList,nTotalFeature);
end

for fold = 1:nPatient
    fprintf('\nClinical fold %d/%d: %s\n',fold,nPatient,patientList{fold});
    trainPatients = setdiff(1:nPatient,fold);

    for a = 1:nAlg
        for b = 1:nBand
            bandCols = (b-1)*nGraphParam + (1:nGraphParam);
            XtrainCell = cell(numel(trainPatients),1);
            YtrainCell = cell(numel(trainPatients),1);

            for k = 1:numel(trainPatients)
                p = trainPatients(k);
                fileName = clinicalFile(patientList{p},datasetLabel{p}, ...
                    hupFolder,materFolder);
                [Xall,Y] = loadClinicalFeature(fileName,patientList{p}, ...
                    algList{a},nTotalFeature);
                XtrainCell{k} = Xall(:,bandCols);
                YtrainCell{k} = Y;
            end

            Xtrain = vertcat(XtrainCell{:});
            Ytrain = vertcat(YtrainCell{:});
            [Xtrain,trainMedian] = imputeTrainingMedian(Xtrain,fold,algList{a},bands{b});

            nNZ = sum(Ytrain == 0);
            nSZ = sum(Ytrain == 1);
            if nNZ == 0 || nSZ == 0
                error('Training data lacks one class in fold %d, %s, %s.', ...
                    fold,algList{a},bands{b});
            end
            cost = [0 1; nNZ/nSZ 0];
            model = fitcknn(Xtrain,Ytrain, ...
                'NumNeighbors',numNeighbors,'Distance','euclidean', ...
                'Standardize',true,'ClassNames',classes,'Cost',cost);

            testFile = clinicalFile(patientList{fold},datasetLabel{fold}, ...
                hupFolder,materFolder);
            [Xall,Ytest] = loadClinicalFeature(testFile,patientList{fold}, ...
                algList{a},nTotalFeature);
            Xtest = Xall(:,bandCols);
            for f = 1:nGraphParam
                bad = ~isfinite(Xtest(:,f));
                Xtest(bad,f) = trainMedian(f);
            end

            Ypred = predict(model,Xtest);
            isNZ = Ytest == 0;
            isSZ = Ytest == 1;
            if ~any(isNZ) || ~any(isSZ)
                error('%s does not contain both NZ and SZ labels.',patientList{fold});
            end

            ClinicalAccuracyNZ(fold,a,b) = mean(Ypred(isNZ) == 0);
            ClinicalAccuracySZ(fold,a,b) = mean(Ypred(isSZ) == 1);
            ClinicalBalancedACC(fold,a,b) = 0.5*( ...
                ClinicalAccuracyNZ(fold,a,b) + ClinicalAccuracySZ(fold,a,b));
            ClinicalOverallACC(fold,a,b) = mean(Ypred == Ytest);
        end
    end
end

if any(~isfinite(ClinicalBalancedACC),'all')
    error('At least one clinical patient-algorithm-band result is invalid.');
end

ClinicalBandData = squeeze(mean(ClinicalBalancedACC,2,'omitnan'));
[ClinicalBF,ClinicalP,ClinicalT] = ...
    computeBFMatrix(ClinicalBandData,BF_cap); %#ok<NASGU>

%% ========================= Combined figure =========================

algorithmColors = makeAlgorithmColors(nAlg);
bfColormap = makeBFColormap(256);

fig = figure('Color','w','Units','pixels', ...
    'Position',[50 50 1800 1450]);
tl = tiledlayout(fig,4,2,'TileSpacing','compact','Padding','compact');

% Row 1: simulation frequency-band accuracy
ax1 = nexttile(tl,1,[1 2]);
plotSimulationAccuracy(ax1,SimChannelACC,algList,bands,algorithmColors);
title(ax1,'LVFA Spike Simulation', ...
    'FontSize',16,'FontWeight','bold');
xlabel(ax1,'');
ylim(ax1,[0.2 1]);
yticks(ax1,0.2:0.2:1);
addPanelLabel(ax1,'(A)');

% Row 2: combined HUP + Mater frequency-band accuracy
ax2 = nexttile(tl,3,[1 2]);
plotClinicalAccuracy(ax2,ClinicalBalancedACC,algList,bands,algorithmColors);
title(ax2,'Real Human Data - HUP & Mater Datasets', ...
    'FontSize',16,'FontWeight','bold');
ylim(ax2,[0.2 1]);
yticks(ax2,0.2:0.2:1);
addPanelLabel(ax2,'(B)');

% Rows 3-4: enlarged BF matrices side by side
ax3 = nexttile(tl,5,[2 1]);
plotBFMatrix(ax3,SimBF,bands,bfColormap,'LVFA Spike Simulation');
addPanelLabel(ax3,'(C)');

ax4 = nexttile(tl,6,[2 1]);
plotBFMatrix(ax4,ClinicalBF,bands,bfColormap,'Real Human Data - HUP & Mater Datasets');
addPanelLabel(ax4,'(D)');

fprintf('\nCombined analysis and figure completed. No files were saved.\n');

%% ========================= Local functions =========================

function F = collapseToBandsKeepConditions(AllFeat,nBand)
    [nRow,nFeat] = size(AllFeat);
    if mod(nFeat,nBand) ~= 0
        error('AllFeat column count %d is not divisible by %d.',nFeat,nBand);
    end
    nCond = nFeat/nBand;
    F = zeros(nRow,nFeat);
    for b = 1:nBand
        F(:,(b-1)*nCond + (1:nCond)) = AllFeat(:,b:nBand:nFeat);
    end
end

function acc = channelLevelLOO(X,Y,k,classes)
    cv = cvpartition(Y,'LeaveOut');
    yTrue = [];
    yPred = [];
    for fold = 1:cv.NumTestSets
        tr = training(cv,fold);
        te = test(cv,fold);
        nNZ = sum(Y(tr) == 0);
        nSZ = sum(Y(tr) == 1);
        if nNZ == 0 || nSZ == 0, continue; end
        cost = [0 1; nNZ/nSZ 0];
        model = fitcknn(X(tr,:),Y(tr), ...
            'NumNeighbors',k,'Distance','euclidean','Standardize',true, ...
            'ClassNames',classes,'Cost',cost);
        yTrue = [yTrue; Y(te)]; %#ok<AGROW>
        yPred = [yPred; predict(model,X(te,:))]; %#ok<AGROW>
    end
    acc = mean(yTrue == yPred);
end

function fileName = clinicalFile(patientID,dataset,hupFolder,materFolder)
    if strcmpi(dataset,'HUP')
        folder = hupFolder;
    elseif strcmpi(dataset,'Mater')
        folder = materFolder;
    else
        error('Unknown dataset label: %s',dataset);
    end
    fileName = fullfile(folder,[patientID '_Features.mat']);
end

function validateClinicalFile(fileName,patientID,algList,nTotalFeature)
    if ~isfile(fileName), error('Feature file not found:\n%s',fileName); end
    info = whos('-file',fileName);
    names = {info.name};
    if ~ismember('Label',names), error('%s is missing Label.',patientID); end
    missing = algList(~ismember(algList,names));
    if ~isempty(missing)
        error('%s is missing: %s',patientID,strjoin(missing,', '));
    end
    L = load(fileName,'Label');
    nLabel = numel(L.Label);
    for a = 1:numel(algList)
        S = load(fileName,algList{a});
        X = S.(algList{a});
        if size(X,1) == nLabel
            nFeat = size(X,2);
        elseif size(X,2) == nLabel
            nFeat = size(X,1);
        else
            error('%s %s feature/label size mismatch.',patientID,algList{a});
        end
        if nFeat ~= nTotalFeature
            error('%s %s has %d features; expected %d.', ...
                patientID,algList{a},nFeat,nTotalFeature);
        end
    end
end

function [X,Y] = loadClinicalFeature(fileName,patientID,alg,nTotalFeature)
    S = load(fileName,'Label',alg);
    Y = double(S.Label(:));
    X = double(S.(alg));
    if size(X,1) ~= numel(Y) && size(X,2) == numel(Y), X = X'; end
    if size(X,1) ~= numel(Y) || size(X,2) ~= nTotalFeature
        error('%s %s has incompatible dimensions.',patientID,alg);
    end
    Y(Y == 2) = 0;             % Treat PZ as NZ
    validLabel = isfinite(Y) & ismember(Y,[0 1]);
    X = X(validLabel,:);
    Y = Y(validLabel);
    if ~any(Y == 0) || ~any(Y == 1)
        error('%s has no valid NZ or SZ channels.',patientID);
    end
end

function [X,med] = imputeTrainingMedian(X,fold,alg,band)
    med = nan(1,size(X,2));
    for f = 1:size(X,2)
        valid = isfinite(X(:,f));
        if ~any(valid)
            error('All training values invalid: fold %d, %s, %s, feature %d.', ...
                fold,alg,band,f);
        end
        med(f) = median(X(valid,f),'omitnan');
        X(~valid,f) = med(f);
    end
end

function [BFmat,Pmat,Tmat] = computeBFMatrix(BandData,BF_cap)
    nBand = size(BandData,2);
    BFmat = nan(nBand);
    Pmat = nan(nBand);
    Tmat = nan(nBand);
    for i = 1:nBand
        for j = 1:nBand
            if i == j, continue; end
            [BF,p,t] = pairedBFBIC(BandData(:,i),BandData(:,j));
            if isinf(BF), BF = BF_cap; end
            BFmat(i,j) = BF;
            Pmat(i,j) = p;
            Tmat(i,j) = t;
        end
    end
end

function [BF,pval,tstat] = pairedBFBIC(x,y)
    valid = isfinite(x) & isfinite(y);
    d = x(valid)-y(valid);
    n = numel(d);
    if n < 3
        BF = NaN; pval = NaN; tstat = NaN; return;
    end
    [~,pval,~,stats] = ttest(d);
    tstat = stats.tstat;
    SSE0 = sum(d.^2);
    SSE1 = sum((d-mean(d)).^2);
    if SSE0 <= 0 || SSE1 <= 0
        BF = Inf;
    else
        BIC0 = n*log(SSE0/n) + log(n);
        BIC1 = n*log(SSE1/n) + 2*log(n);
        BF = exp((BIC0-BIC1)/2);
    end
end

function C = makeAlgorithmColors(nAlg)
    n = 6;
    blueGreen = [linspace(0,0,n)',linspace(.3,.8,n)',linspace(.8,.2,n)'];
    redYellow = [linspace(.8,1,n)',linspace(0,.9,n)',zeros(n,1)];
    C = [blueGreen;redYellow;.6 .2 .8];
    if size(C,1) < nAlg, C = lines(nAlg); end
end

function cmap = makeBFColormap(nColor)
    blue = [.10 .30 .90]; yellow = [1 .90 .10]; red = [.90 .05 .05];
    nLow = round(nColor/2);
    nHigh = nColor-nLow;
    low = [linspace(blue(1),yellow(1),nLow)', ...
           linspace(blue(2),yellow(2),nLow)', ...
           linspace(blue(3),yellow(3),nLow)'];
    high = [linspace(yellow(1),red(1),nHigh)', ...
            linspace(yellow(2),red(2),nHigh)', ...
            linspace(yellow(3),red(3),nHigh)'];
    cmap = [low;high];
end

function plotSimulationAccuracy(ax,data,algList,bands,C)
    hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    nBand = numel(bands); nAlg = numel(algList);
    offsets = linspace(-.18,.18,nAlg);
    hLeg = gobjects(nAlg,1);
    for b = 1:nBand
        allVals = vertcat(data{b,:});
        if isempty(allVals), continue; end
        boxchart(ax,b*ones(size(allVals)),allVals, ...
            'BoxFaceColor',[.65 .65 .65],'BoxFaceAlpha',.22, ...
            'BoxEdgeColor',[.2 .2 .2],'WhiskerLineColor',[.2 .2 .2], ...
            'MarkerStyle','none','BoxWidth',.45);
        for a = 1:nAlg
            vals = data{b,a};
            if isempty(vals), continue; end
            jitter = max(min(.035*randn(size(vals)),.05),-.05);
            scatter(ax,b+offsets(a)+jitter,vals,42,C(a,:),'filled', ...
                'MarkerFaceAlpha',.65,'MarkerEdgeColor',[.2 .2 .2], ...
                'MarkerEdgeAlpha',.4,'LineWidth',.4);
            if b == 1
                hLeg(a) = scatter(ax,nan,nan,55,C(a,:),'filled', ...
                    'MarkerFaceAlpha',.85,'MarkerEdgeColor','k');
            end
        end
    end
    formatAccuracyAxis(ax,bands);
    legend(ax,hLeg,algList,'Orientation','vertical','Box','off', ...
        'Location','northeast','FontSize',9);
end

function plotClinicalAccuracy(ax,data,algList,bands,C)
    hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    nBand = numel(bands); nAlg = numel(algList);
    offsets = linspace(-.35,.35,nAlg);
    boxes = gobjects(nBand,1);
    for b = 1:nBand
        allVals = [];
        for a = 1:nAlg
            vals = squeeze(data(:,a,b));
            allVals = [allVals;vals(isfinite(vals))]; %#ok<AGROW>
        end
        if isempty(allVals), continue; end
        for a = 1:nAlg
            vals = squeeze(data(:,a,b));
            vals = vals(isfinite(vals));
            if isempty(vals), continue; end
            jitter = max(min(.015*randn(size(vals)),.025),-.025);
            scatter(ax,b+offsets(a)+jitter,vals,34,C(a,:),'filled', ...
                'MarkerFaceAlpha',.65,'MarkerEdgeColor',[.2 .2 .2], ...
                'MarkerEdgeAlpha',.4,'LineWidth',.4);
        end
        boxes(b) = boxchart(ax,b*ones(size(allVals)),allVals, ...
            'BoxFaceColor',[.65 .65 .65],'BoxFaceAlpha',.28, ...
            'BoxEdgeColor',[.1 .1 .1],'WhiskerLineColor',[.1 .1 .1], ...
            'MarkerStyle','none','BoxWidth',.50,'LineWidth',1.2);
    end
    boxes = boxes(isgraphics(boxes));
    if ~isempty(boxes), uistack(boxes,'top'); end
    formatAccuracyAxis(ax,bands);
end

function formatAccuracyAxis(ax,bands)
    set(ax,'LineWidth',1.2,'FontSize',11,'FontWeight','bold', ...
        'TickDir','in','GridAlpha',.18,'XTick',1:numel(bands), ...
        'XTickLabel',bands,'XTickLabelRotation',0);
    xlim(ax,[.4 numel(bands)+.6]); ylim(ax,[0 1.10]); yticks(ax,0:.2:1);
    xlabel(ax,'Frequency Band','FontSize',12,'FontWeight','bold');
    ylabel(ax,'Accuracy','FontSize',12,'FontWeight','bold');
end

function plotBFMatrix(ax,BFmat,bands,cmap,plotTitle)
    colorData = min(BFmat,10);

    % Self-comparisons are not meaningful. Force the complete diagonal to
    % NaN so that it cannot inherit the high-BF red colour.
    nBand = numel(bands);
    colorData(1:nBand+1:end) = NaN;

    imagesc(ax,colorData,'AlphaData',~isnan(colorData));
    axis(ax,'square');
    set(ax,'Color','w','XTick',1:numel(bands),'XTickLabel',bands, ...
        'YTick',1:numel(bands),'YTickLabel',bands,'FontSize',11, ...
        'FontWeight','bold','TickDir','out','Box','on','LineWidth',1.5);
    xtickangle(ax,90); clim(ax,[0 10]); colormap(ax,cmap);
    title(ax,plotTitle,'FontSize',14,'FontWeight','bold');
    cb = colorbar(ax);
    cb.Label.String = 'Bayes Factor';
    cb.Label.FontSize = 11;
    cb.Label.FontWeight = 'bold';
    cb.Ticks = [1 5 10];
    cb.TickLabels = {'1','5','10+'};
    hold(ax,'on');

    % Explicit white diagonal cells ensure that the self-comparisons remain
    % white both on screen and after export, independently of renderer
    % transparency behaviour.
    for diagonalIndex = 1:nBand
        rectangle(ax, ...
            'Position',[diagonalIndex-0.5 diagonalIndex-0.5 1 1], ...
            'FaceColor','w', ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    rectangle(ax,'Position',[.5 .5 numel(bands) numel(bands)], ...
        'EdgeColor','k','LineWidth',2);
    for i = 1:numel(bands)
        for j = 1:numel(bands)
            if i == j || isnan(BFmat(i,j)), continue; end
            val = BFmat(i,j);
            if val >= 1e6
                txt = sprintf('%.1e',val);
            elseif val >= 1000
                txt = sprintf('%.0f',val);
            elseif val >= 100
                txt = sprintf('%.1f',val);
            else
                txt = sprintf('%.2f',val);
            end
            txtColor = [0 0 0];
            if colorData(i,j) >= 7, txtColor = [1 1 1]; end
            text(ax,j,i,txt,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','FontSize',12, ...
                'FontWeight','bold','Color',txtColor);
        end
    end
    hold(ax,'off');
end

function addPanelLabel(ax,labelText)
    text(ax,-0.06,1.08,labelText, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'FontSize',15, ...
        'FontWeight','bold', ...
        'Clipping','off');
end

