%% ========================================================================
% HUP LMFIT Patient-Level Leave-One-Out KNN
% Epilepsy Duration versus Balanced Accuracy
%
% Classification:
%   NZ = 0
%   SZ = 1
%
% Validation:
%   Patient-level leave-one-out cross-validation
%
% Classifier:
%   Medium KNN
%   Number of neighbours = 10
%   Euclidean distance
%   Standardisation = true
%
% Dynamic cost:
%   Misclassification cost for SZ:
%
%       number of training NZ channels / number of training SZ channels
%
% Patient-level result:
%
%   NZ accuracy
%   SZ accuracy
%   Balanced accuracy = mean(NZ accuracy, SZ accuracy)
%   Overall accuracy
%
% Scatter analysis:
%
%   X-axis = Epilepsy duration in years
%   Y-axis = Patient-level LMFIT balanced accuracy
%
% Statistics:
%
%   Pearson correlation
%   Spearman correlation
%   Linear regression
%   95% confidence interval
%% ========================================================================

clc;
clear;
close all;

rng(1,'twister');

%% ========================================================================
%% Basic parameters
%% ========================================================================

algorithmName = 'LMFIT';

featureFolder = ...
    'G:\SEEG_reference\Code\Features\HUP_Features_Graph';

%% ========================================================================
%% KNN settings
%% ========================================================================

classNames = [0 1];

% Medium KNN
numberNeighbours = 10;

% Show patient IDs next to scatter points.
% Setting this to true may make the figure crowded.

showPatientLabels = false;

%% ========================================================================
%% Clinical patient list
%% ========================================================================

patientList = { ...
    'HUP060'
    'HUP064'
    'HUP065'
    'HUP070'
    'HUP074'
    'HUP075'
    'HUP080'
    'HUP082'
    'HUP086'
    'HUP087'
    'HUP088'
    'HUP089'
    'HUP094'
    'HUP097'
    'HUP105'
    'HUP106'
    'HUP107'
    'HUP111'
    'HUP112'
    'HUP114'
    'HUP116'
    'HUP117'
    'HUP123'
    'HUP126'
    'HUP130'
    'HUP133'
    'HUP134'
    'HUP135'
    'HUP138'
    'HUP139'
    'HUP140'
    'HUP141'
    'HUP142'
    'HUP144'
    'HUP146'
    'HUP148'
    'HUP150'
    'HUP151'
    'HUP157'
    'HUP158'
    'HUP160'
    'HUP162'
    'HUP163'
    'HUP164'
    'HUP166'
    'HUP171'
    'HUP172'
    'HUP173'
    'HUP177'
    'HUP179'
    'HUP180'
    'HUP181'
    'HUP185'
    'HUP187'
    'HUP188'
    'HUP190'
};

patientList = patientList(:);

numberPatients = numel(patientList);

if numberPatients ~= 56

    error( ...
        'Expected 56 clinical patients, but found %d.', ...
        numberPatients);
end

%% ========================================================================
%% Epilepsy duration
%% ========================================================================
% These values follow exactly the same order as patientList.
%
% Unit: years
%
% HUP165 is not included because it is not part of the 56-patient
% Clinical cohort.

patientDuration = [ ...
    30  % HUP060
    18  % HUP064
    34  % HUP065
    21  % HUP070
    20  % HUP074
     5  % HUP075
     6  % HUP080
    22  % HUP082
     8  % HUP086
     5  % HUP087
    34  % HUP088
     6  % HUP089
    28  % HUP094
     2  % HUP097
    12  % HUP105
    21  % HUP106
    31  % HUP107
    12  % HUP111
    21  % HUP112
    20  % HUP114
    17  % HUP116
    27  % HUP117
     3  % HUP123
     4  % HUP126
    26  % HUP130
     5  % HUP133
    24  % HUP134
     3  % HUP135
     9  % HUP138
    20  % HUP139
    21  % HUP140
    16  % HUP141
    15  % HUP142
    26  % HUP144
    12  % HUP146
     7  % HUP148
    13  % HUP150
    27  % HUP151
     9  % HUP157
    25  % HUP158
    30  % HUP160
    14  % HUP162
    10  % HUP163
    20  % HUP164
    22  % HUP166
    44  % HUP171
    26  % HUP172
    12  % HUP173
    37  % HUP177
     7  % HUP179
    26  % HUP180
    15  % HUP181
    29  % HUP185
     7  % HUP187
    15  % HUP188
    13  % HUP190
];

patientDuration = patientDuration(:);

if numel(patientDuration) ~= numberPatients

    error([ ...
        'The number of duration values (%d) does not match ' ...
        'the number of patients (%d).'], ...
        numel(patientDuration), ...
        numberPatients);
end

%% ========================================================================
%% Initialise patient-level result storage
%% ========================================================================

AccuracyNZ = nan(numberPatients,1);
AccuracySZ = nan(numberPatients,1);

% Balanced accuracy
AccuracyMean = nan(numberPatients,1);

AccuracyOverall = nan(numberPatients,1);

CostValue = nan(numberPatients,1);

NumberTrainingNZ = nan(numberPatients,1);
NumberTrainingSZ = nan(numberPatients,1);

NumberTestNZ = nan(numberPatients,1);
NumberTestSZ = nan(numberPatients,1);

FoldID = (1:numberPatients)';

analysisCompleted = false(numberPatients,1);

%% ========================================================================
%% Print analysis information
%% ========================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('HUP LMFIT Patient-Level Leave-One-Out KNN\n');
fprintf('============================================================\n');
fprintf('Patients: %d\n',numberPatients);
fprintf('Algorithm: %s\n',algorithmName);
fprintf('KNN neighbours: %d\n',numberNeighbours);
fprintf('Distance: Euclidean\n');
fprintf('Standardisation: true\n');
fprintf('Dynamic cost: training NZ/SZ ratio\n');
fprintf('============================================================\n');

%% ========================================================================
%% Patient-level leave-one-out cross-validation
%% ========================================================================

for fold = 1:numberPatients

    testPatientIndex = fold;

    trainingPatientIndices = setdiff( ...
        1:numberPatients, ...
        testPatientIndex);

    testPatientID = ...
        patientList{testPatientIndex};

    fprintf('\n');
    fprintf('============================================================\n');
    fprintf( ...
        'LOO fold %d/%d\n', ...
        fold, ...
        numberPatients);

    fprintf( ...
        'Test patient: %s\n', ...
        testPatientID);

    fprintf('============================================================\n');

    %% ====================================================================
    % Combine LMFIT features from all training patients
    %% ====================================================================

    allTrainingFeatures = [];
    allTrainingLabels = [];

    validTrainingPatients = {};

    expectedNumberFeatures = [];

    for trainingNumber = 1:numel(trainingPatientIndices)

        trainingPatientIndex = ...
            trainingPatientIndices(trainingNumber);

        trainingPatientID = ...
            patientList{trainingPatientIndex};

        trainingFile = fullfile( ...
            featureFolder, ...
            [trainingPatientID '_Features.mat']);

        if ~isfile(trainingFile)

            warning( ...
                'Training file not found: %s. Skipping.', ...
                trainingFile);

            continue;
        end

        trainingData = load( ...
            trainingFile, ...
            'Label', ...
            algorithmName);

        if ~isfield(trainingData,'Label')

            warning( ...
                '%s does not contain Label. Skipping.', ...
                trainingPatientID);

            continue;
        end

        if ~isfield(trainingData,algorithmName)

            warning( ...
                '%s does not contain %s. Skipping.', ...
                trainingPatientID, ...
                algorithmName);

            continue;
        end

        trainingLabels = ...
            double(trainingData.Label(:));

        trainingFeatures = ...
            double(trainingData.(algorithmName));

        %% --------------------------------------------------------------
        % Ensure feature orientation:
        %
        % rows    = channels
        % columns = features
        %% --------------------------------------------------------------

        if size(trainingFeatures,1) ~= ...
                numel(trainingLabels) && ...
                size(trainingFeatures,2) == ...
                numel(trainingLabels)

            trainingFeatures = ...
                trainingFeatures';
        end

        if size(trainingFeatures,1) ~= ...
                numel(trainingLabels)

            warning([ ...
                'Feature/label size mismatch for %s. ' ...
                'Feature size = %s, labels = %d. Skipping.'], ...
                trainingPatientID, ...
                mat2str(size(trainingFeatures)), ...
                numel(trainingLabels));

            continue;
        end

        %% --------------------------------------------------------------
        % Validate class labels
        %% --------------------------------------------------------------

        validClassLabels = ismember( ...
            trainingLabels, ...
            classNames);

        if any(~validClassLabels)

            warning([ ...
                '%s contains labels outside NZ=0 and SZ=1. ' ...
                'Invalid rows will be removed.'], ...
                trainingPatientID);

            trainingFeatures = ...
                trainingFeatures(validClassLabels,:);

            trainingLabels = ...
                trainingLabels(validClassLabels);
        end

        %% --------------------------------------------------------------
        % Remove rows containing NaN or Inf
        %% --------------------------------------------------------------

        finiteTrainingRows = ...
            all(isfinite(trainingFeatures),2) & ...
            isfinite(trainingLabels);

        if any(~finiteTrainingRows)

            warning( ...
                '%s contains %d non-finite training rows. Removing them.', ...
                trainingPatientID, ...
                sum(~finiteTrainingRows));

            trainingFeatures = ...
                trainingFeatures(finiteTrainingRows,:);

            trainingLabels = ...
                trainingLabels(finiteTrainingRows);
        end

        if isempty(trainingFeatures)

            warning( ...
                '%s has no valid LMFIT training rows. Skipping.', ...
                trainingPatientID);

            continue;
        end

        %% --------------------------------------------------------------
        % Confirm consistent number of features
        %% --------------------------------------------------------------

        if isempty(expectedNumberFeatures)

            expectedNumberFeatures = ...
                size(trainingFeatures,2);

        elseif size(trainingFeatures,2) ~= ...
                expectedNumberFeatures

            warning([ ...
                '%s has %d LMFIT features, but %d were expected. ' ...
                'Skipping.'], ...
                trainingPatientID, ...
                size(trainingFeatures,2), ...
                expectedNumberFeatures);

            continue;
        end

        %% --------------------------------------------------------------
        % Add patient data to combined training data
        %% --------------------------------------------------------------

        allTrainingFeatures = [ ...
            allTrainingFeatures
            trainingFeatures]; %#ok<AGROW>

        allTrainingLabels = [ ...
            allTrainingLabels
            trainingLabels]; %#ok<AGROW>

        validTrainingPatients{end+1,1} = ...
            trainingPatientID; %#ok<SAGROW>
    end

    %% ====================================================================
    % Validate combined training data
    %% ====================================================================

    if isempty(allTrainingFeatures)

        warning( ...
            'No valid LMFIT training data in fold %d. Skipping.', ...
            fold);

        continue;
    end

    trainingNZ = sum( ...
        allTrainingLabels == 0);

    trainingSZ = sum( ...
        allTrainingLabels == 1);

    NumberTrainingNZ(fold) = trainingNZ;
    NumberTrainingSZ(fold) = trainingSZ;

    if trainingNZ == 0 || trainingSZ == 0

        warning([ ...
            'Training data contains only one class in fold %d. ' ...
            'Skipping.'], ...
            fold);

        continue;
    end

    if size(allTrainingFeatures,1) < numberNeighbours

        warning([ ...
            'Fold %d contains only %d training samples, fewer than ' ...
            '%d neighbours. Skipping.'], ...
            fold, ...
            size(allTrainingFeatures,1), ...
            numberNeighbours);

        continue;
    end

    %% ====================================================================
    % Dynamic misclassification cost
    %% ====================================================================
    % Class order:
    %
    %   Row/column 1 = NZ = 0
    %   Row/column 2 = SZ = 1
    %
    % Cost matrix:
    %
    %                 Predicted NZ    Predicted SZ
    % True NZ              0               1
    % True SZ       dynamic cost            0

    dynamicCostValue = ...
        trainingNZ/trainingSZ;

    Cost = [ ...
        0                    1
        dynamicCostValue     0];

    CostValue(fold) = ...
        dynamicCostValue;

    fprintf( ...
        ['Training patients = %d | Training channels = %d | ' ...
        'NZ = %d | SZ = %d | Dynamic cost = %.4f\n'], ...
        numel(validTrainingPatients), ...
        size(allTrainingFeatures,1), ...
        trainingNZ, ...
        trainingSZ, ...
        dynamicCostValue);

    %% ====================================================================
    % Train LMFIT Medium KNN
    %% ====================================================================

    trainedKNN = fitcknn( ...
        allTrainingFeatures, ...
        allTrainingLabels, ...
        'NumNeighbors',numberNeighbours, ...
        'Distance','euclidean', ...
        'Standardize',true, ...
        'ClassNames',classNames, ...
        'Cost',Cost);

    %% ====================================================================
    % Load test patient
    %% ====================================================================

    testFile = fullfile( ...
        featureFolder, ...
        [testPatientID '_Features.mat']);

    if ~isfile(testFile)

        warning( ...
            'Test file not found: %s. Skipping.', ...
            testFile);

        continue;
    end

    testData = load( ...
        testFile, ...
        'Label', ...
        algorithmName);

    if ~isfield(testData,'Label')

        warning( ...
            '%s does not contain Label. Skipping.', ...
            testPatientID);

        continue;
    end

    if ~isfield(testData,algorithmName)

        warning( ...
            '%s does not contain %s. Skipping.', ...
            testPatientID, ...
            algorithmName);

        continue;
    end

    testLabelsOriginal = ...
        double(testData.Label(:));

    testFeaturesOriginal = ...
        double(testData.(algorithmName));

    %% ====================================================================
    % Ensure test feature orientation
    %% ====================================================================

    if size(testFeaturesOriginal,1) ~= ...
            numel(testLabelsOriginal) && ...
            size(testFeaturesOriginal,2) == ...
            numel(testLabelsOriginal)

        testFeaturesOriginal = ...
            testFeaturesOriginal';
    end

    if size(testFeaturesOriginal,1) ~= ...
            numel(testLabelsOriginal)

        warning([ ...
            'Feature/label size mismatch for test patient %s. ' ...
            'Feature size = %s, labels = %d. Skipping.'], ...
            testPatientID, ...
            mat2str(size(testFeaturesOriginal)), ...
            numel(testLabelsOriginal));

        continue;
    end

    if size(testFeaturesOriginal,2) ~= ...
            expectedNumberFeatures

        warning([ ...
            'Test patient %s has %d features, but %d were expected. ' ...
            'Skipping.'], ...
            testPatientID, ...
            size(testFeaturesOriginal,2), ...
            expectedNumberFeatures);

        continue;
    end

    %% ====================================================================
    % Validate test labels and feature values
    %% ====================================================================

    validTestRows = ...
        ismember(testLabelsOriginal,classNames) & ...
        isfinite(testLabelsOriginal) & ...
        all(isfinite(testFeaturesOriginal),2);

    if any(~validTestRows)

        warning( ...
            '%s contains %d invalid test rows. They will be excluded.', ...
            testPatientID, ...
            sum(~validTestRows));
    end

    testFeatures = ...
        testFeaturesOriginal(validTestRows,:);

    testLabels = ...
        testLabelsOriginal(validTestRows);

    if isempty(testFeatures)

        warning( ...
            '%s has no valid LMFIT test rows. Skipping.', ...
            testPatientID);

        continue;
    end

    testNZ = sum(testLabels == 0);
    testSZ = sum(testLabels == 1);

    NumberTestNZ(fold) = testNZ;
    NumberTestSZ(fold) = testSZ;

    if testNZ == 0 || testSZ == 0

        warning([ ...
            '%s does not contain both NZ and SZ test channels. ' ...
            'Balanced accuracy may be incomplete.'], ...
            testPatientID);
    end

    %% ====================================================================
    % Predict test-patient channel labels
    %% ====================================================================

    predictedLabels = predict( ...
        trainedKNN, ...
        testFeatures);

    predictedLabels = double( ...
        predictedLabels(:));

    %% ====================================================================
    % Calculate patient-level accuracy
    %% ====================================================================

    nzRows = testLabels == 0;
    szRows = testLabels == 1;

    if any(nzRows)

        AccuracyNZ(fold) = mean( ...
            predictedLabels(nzRows) == 0);
    end

    if any(szRows)

        AccuracySZ(fold) = mean( ...
            predictedLabels(szRows) == 1);
    end

    % Balanced accuracy:
    %
    % Mean of class-specific NZ and SZ accuracy.

    AccuracyMean(fold) = mean( ...
        [AccuracyNZ(fold),AccuracySZ(fold)], ...
        'omitnan');

    AccuracyOverall(fold) = mean( ...
        predictedLabels == testLabels);

    analysisCompleted(fold) = ...
        isfinite(AccuracyMean(fold));

    fprintf( ...
        ['%s | LMFIT | NZ accuracy = %.4f | ' ...
        'SZ accuracy = %.4f | Balanced accuracy = %.4f | ' ...
        'Overall accuracy = %.4f\n'], ...
        testPatientID, ...
        AccuracyNZ(fold), ...
        AccuracySZ(fold), ...
        AccuracyMean(fold), ...
        AccuracyOverall(fold));

end

%% ========================================================================
%% Select valid patients for duration scatter analysis
%% ========================================================================

validScatterPatients = ...
    isfinite(patientDuration) & ...
    isfinite(AccuracyMean);

scatterPatientIDs = ...
    patientList(validScatterPatients);

scatterDuration = ...
    patientDuration(validScatterPatients);

scatterBalancedAccuracy = ...
    AccuracyMean(validScatterPatients);

scatterNZAccuracy = ...
    AccuracyNZ(validScatterPatients);

scatterSZAccuracy = ...
    AccuracySZ(validScatterPatients);

scatterOverallAccuracy = ...
    AccuracyOverall(validScatterPatients);

numberValidScatterPatients = ...
    sum(validScatterPatients);

if numberValidScatterPatients < 3

    error([ ...
        'At least three valid patients are required for the scatter ' ...
        'analysis. Only %d patients were available.'], ...
        numberValidScatterPatients);
end

%% ========================================================================
%% Pearson correlation
%% ========================================================================

[pearsonR,pearsonP] = corr( ...
    scatterDuration(:), ...
    scatterBalancedAccuracy(:), ...
    'Type','Pearson', ...
    'Rows','complete');

%% ========================================================================
%% Spearman correlation
%% ========================================================================

[spearmanR,spearmanP] = corr( ...
    scatterDuration(:), ...
    scatterBalancedAccuracy(:), ...
    'Type','Spearman', ...
    'Rows','complete');

%% ========================================================================
%% Linear regression
%% ========================================================================

regressionModel = fitlm( ...
    scatterDuration, ...
    scatterBalancedAccuracy);

regressionSlope = ...
    regressionModel.Coefficients.Estimate(2);

regressionSlopeP = ...
    regressionModel.Coefficients.pValue(2);

regressionR2 = ...
    regressionModel.Rsquared.Ordinary;

adjustedRegressionR2 = ...
    regressionModel.Rsquared.Adjusted;

fprintf('\n');
fprintf('============================================================\n');
fprintf('LMFIT Balanced Accuracy versus Epilepsy Duration\n');
fprintf('============================================================\n');

fprintf( ...
    'Valid patients: %d/%d\n', ...
    numberValidScatterPatients, ...
    numberPatients);

fprintf( ...
    'Pearson r = %.4f, p = %.4g\n', ...
    pearsonR, ...
    pearsonP);

fprintf( ...
    'Spearman rho = %.4f, p = %.4g\n', ...
    spearmanR, ...
    spearmanP);

fprintf( ...
    'Regression slope = %.6f, p = %.4g\n', ...
    regressionSlope, ...
    regressionSlopeP);

fprintf( ...
    'Regression R-squared = %.4f\n', ...
    regressionR2);

fprintf( ...
    'Adjusted R-squared = %.4f\n', ...
    adjustedRegressionR2);

%% ========================================================================
%% Generate regression line and 95% confidence interval
%% ========================================================================

xFit = linspace( ...
    min(scatterDuration), ...
    max(scatterDuration), ...
    250)';

[yFit,yConfidenceInterval] = predict( ...
    regressionModel, ...
    xFit, ...
    'Alpha',0.05, ...
    'Prediction','curve');

%% ========================================================================
%% Create scatter plot
%% ========================================================================

figureHandle = figure( ...
    'Color','w', ...
    'Position',[100 100 920 700]);

ax = axes(figureHandle);

hold(ax,'on');
grid(ax,'on');
box(ax,'on');

set(ax, ...
    'LineWidth',1.2, ...
    'FontSize',18, ...
    'FontWeight','bold', ...
    'TickDir','in', ...
    'GridAlpha',0.18, ...
    'Layer','top');

% LMFIT colour and confidence-interval colour

lmfitColor = [0.6 0.2 0.8];
confidenceColor = [0.55 0.55 0.55];

%% 95% confidence interval

confidenceHandle = patch( ...
    ax, ...
    [xFit;flipud(xFit)], ...
    [ ...
    yConfidenceInterval(:,1); ...
    flipud(yConfidenceInterval(:,2))], ...
    confidenceColor, ...
    'FaceAlpha',0.22, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

%% Linear regression line

regressionHandle = plot( ...
    ax, ...
    xFit, ...
    yFit, ...
    'k--', ...
    'LineWidth',2, ...
    'HandleVisibility','off');

%% Patient-level balanced accuracy

scatterHandle = scatter( ...
    ax, ...
    scatterDuration, ...
    scatterBalancedAccuracy, ...
    100, ...
    lmfitColor, ...
    'filled', ...
    'MarkerEdgeColor','k', ...
    'LineWidth',0.8);

uistack(scatterHandle,'top');

%% ========================================================================
%% Optional patient labels
%% ========================================================================

if showPatientLabels

    for patientNumber = 1:numberValidScatterPatients

        text( ...
            ax, ...
            scatterDuration(patientNumber)+0.35, ...
            scatterBalancedAccuracy(patientNumber), ...
            scatterPatientIDs{patientNumber}, ...
            'FontSize',7.5, ...
            'FontWeight','normal', ...
            'Color',[0.20 0.20 0.20], ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','middle');
    end
end

%% ========================================================================
%% Axis formatting
%% ========================================================================

durationRange = range(scatterDuration);

if durationRange > 0

    xPadding = max( ...
        1, ...
        0.05*durationRange);

else

    xPadding = 1;
end

xlim(ax,[0 45]);

ylim(ax,[0.2 1]);

xticks(ax,0:5:45);
yticks(ax,0.2:0.1:1);

xlabel( ...
    ax, ...
    'Epilepsy Duration (years)', ...
    'FontSize',18, ...
    'FontWeight','bold');

ylabel( ...
    ax, ...
    'Accuracy', ...
    'FontSize',18, ...
    'FontWeight','bold');

title( ...
    ax, ...
    sprintf( ...
    'Pearson Correlation (r = %.2f, p = %.3f)', ...
    pearsonR,pearsonP), ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ========================================================================
%% Print patient-level results
%% ========================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('Patient-Level LMFIT LOO Results\n');
fprintf('============================================================\n');

for patientNumber = 1:numberValidScatterPatients

    fprintf([ ...
        '%s | Duration = %.1f years | ' ...
        'NZ = %.4f | SZ = %.4f | ' ...
        'Balanced = %.4f | Overall = %.4f\n'], ...
        scatterPatientIDs{patientNumber}, ...
        scatterDuration(patientNumber), ...
        scatterNZAccuracy(patientNumber), ...
        scatterSZAccuracy(patientNumber), ...
        scatterBalancedAccuracy(patientNumber), ...
        scatterOverallAccuracy(patientNumber));
end

fprintf('\n');
fprintf('============================================================\n');
fprintf('Analysis Completed\n');
fprintf('============================================================\n');
disp('HUP LMFIT patient-level LOO duration plot finished.');

