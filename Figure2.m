clc;
clear;
close all;

%% ================== Figure settings ==================

fig = figure( ...
    'Units','normalized', ...
    'Position',[0.05 0.05 0.9 0.9], ...
    'Color','w');

tl = tiledlayout( ...
    fig,6,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Signal colours
SZ_color = [0.8500 0.3250 0.0980];   % Orange
NZ_color = [0 0.4470 0.7410];        % Blue

fs_target = 500;

%% ================== 2D travelling-wave simulation ==================

simulation2DFile = [ ...
    'G:\SEEG_reference\Code\Raw_Data_Collection\' ...
    'Simulation_Raw_Collection\Spiking_model_4A_long.mat'];

simulation2D = load(simulation2DFile,'LFPs');

Input_data = simulation2D.LFPs(:,1:(10*fs_target));
SZ = Input_data(150,:);
NZ = Input_data(1900,:);

[relative_t,TF_SZ,TF_NZ] = calculateTimeFrequency( ...
    SZ,NZ,fs_target,2);

plotSignalAndCWT( ...
    tl,[1 3 5],relative_t,SZ,NZ,TF_SZ,TF_NZ, ...
    SZ_color,NZ_color,[-2 7],[-2 0 4], ...
    'Non-Spiking Simulation',false);

%% ================== 1D tonic-clonic evolution simulation ==================

simulation1DFile = [ ...
    'G:\SEEG_reference\Code\Raw_Data_Collection\' ...
    'Simulation_Raw_Collection\Spiking_model_4B_long.mat'];

simulation1D = load(simulation1DFile,'LFPs');

Input_data = simulation1D.LFPs(:,1:(10*fs_target));
SZ = Input_data(125,:);
NZ = Input_data(1950,:);

[relative_t,TF_SZ,TF_NZ] = calculateTimeFrequency( ...
    SZ,NZ,fs_target,2);

plotSignalAndCWT( ...
    tl,[7 9 11],relative_t,SZ,NZ,TF_SZ,TF_NZ, ...
    SZ_color,NZ_color,[-2 7],[-2 0 4], ...
    'LVFA Spiking Simulation',true);

%% ================== HUP preprocessing ==================

% The HUP recordings are resampled to 500 Hz and filtered using a
% zero-phase FIR notch filter centred at 60 Hz.

f0 = 60;          % Notch-filter centre frequency
bw = 2;           % Stopband width: 60 +/- 1 Hz
n = 1000;         % FIR filter order

b_notch = fir1( ...
    n, ...
    [(f0-bw/2)/(fs_target/2),(f0+bw/2)/(fs_target/2)], ...
    'stop');

notch_filter = @(x) filtfilt(b_notch,1,double(x));

%% ================== HUP133: Seizure 1 ==================

hupFolder = [ ...
    'G:\SEEG_reference\Code\Raw_Data_Collection\' ...
    'HUP_Raw_Collection'];

HUP133_NZ = load( ...
    fullfile(hupFolder,'HUP133_Seizure1_NZ.mat'), ...
    'data');

HUP133_SZ = load( ...
    fullfile(hupFolder,'HUP133_Seizure1_SZ.mat'), ...
    'data');

NZ = HUP133_NZ.data(70,:);
SZ = HUP133_SZ.data(2,:);

fs_orig = 512;
SZ = resample(SZ,fs_target,fs_orig);
NZ = resample(NZ,fs_target,fs_orig);
SZ = notch_filter(SZ);
NZ = notch_filter(NZ);

[relative_t,TF_SZ,TF_NZ] = calculateTimeFrequency( ...
    SZ,NZ,fs_target,10);

plotSignalAndCWT( ...
    tl,[2 4 6],relative_t,SZ,NZ,TF_SZ,TF_NZ, ...
    SZ_color,NZ_color,[-10 10],[-5 0 5], ...
    'HUP133 Subject Seizure 1',false);

%% ================== HUP190: Seizure 2 ==================

HUP190_NZ = load( ...
    fullfile(hupFolder,'HUP190_Seizure2_NZ.mat'), ...
    'data');

HUP190_SZ = load( ...
    fullfile(hupFolder,'HUP190_Seizure2_SZ.mat'), ...
    'data');

NZ = HUP190_NZ.data(120,:);
SZ = HUP190_SZ.data(6,:);

fs_orig = 1024;
SZ = resample(SZ,fs_target,fs_orig);
NZ = resample(NZ,fs_target,fs_orig);
SZ = notch_filter(SZ);
NZ = notch_filter(NZ);

[relative_t,TF_SZ,TF_NZ] = calculateTimeFrequency( ...
    SZ,NZ,fs_target,10);

plotSignalAndCWT( ...
    tl,[8 10 12],relative_t,SZ,NZ,TF_SZ,TF_NZ, ...
    SZ_color,NZ_color,[-10 10],[-5 0 5], ...
    'HUP190 Subject Seizure 2',true);

%% ================== Apply consistent font size ==================

% Set subplot titles, axis labels, tick labels and legends to 14 pt.
set( ...
    findall(fig,'-property','FontSize'), ...
    'FontSize',14);

%% ================== Overall figure title ==================

sgtitle( ...
    tl, ...
    'Power Spectrum of Simulation Data and Real Human Data', ...
    'FontSize',20, ...
    'FontWeight','bold');

%% ================== Panel labels ==================

labelTiles = [1 7 2 8];
panelLabels = {'(A)','(B)','(C)','(D)'};

for k = 1:numel(labelTiles)
    ax = nexttile(tl,labelTiles(k));

    text(ax,0.02,0.96,panelLabels{k}, ...
        'Units','normalized', ...
        'FontSize',20, ...
        'FontWeight','bold', ...
        'Color','k', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','top');
end

%% ========================================================================
%% Local function: Calculate time-frequency representations
%% ========================================================================

function [relative_t,TF_SZ,TF_NZ] = calculateTimeFrequency( ...
    SZ,NZ,fs,onsetTime)

    t = (0:length(SZ)-1)/fs;
    relative_t = t-onsetTime;

    TF_SZ = log10(abs(tfa_morlet(SZ,fs,1,120,1)));
    TF_SZ(TF_SZ < 0) = 0;

    TF_NZ = log10(abs(tfa_morlet(NZ,fs,1,120,1)));
    TF_NZ(TF_NZ < 0) = 0;
end

%% ========================================================================
%% Local function: Plot raw signal and CWT panels
%% ========================================================================

function plotSignalAndCWT( ...
    tl,tileNumbers,relative_t,SZ,NZ,TF_SZ,TF_NZ, ...
    SZ_color,NZ_color,xLimits,regionTimes,rawTitle,showXLabel)

    %% Raw signals

    axRaw = nexttile(tl,tileNumbers(1));

    plot(axRaw,relative_t,SZ, ...
        'Color',SZ_color,'LineWidth',1.2);

    hold(axRaw,'on');

    plot(axRaw,relative_t,NZ, ...
        'Color',NZ_color,'LineWidth',1.2);

    xline(axRaw,0,'--r','LineWidth',2);
    xlim(axRaw,xLimits);
    ylabel(axRaw,'Amplitude');
    title(axRaw,rawTitle);
    legend(axRaw,{'SZ','NZ'});

    addAnalysisRectangles(axRaw,regionTimes);

    %% SZ time-frequency representation

    axSZ = nexttile(tl,tileNumbers(2));

    imagesc(axSZ,relative_t,1:120,TF_SZ);
    axis(axSZ,'xy');
    xline(axSZ,0,'--r','LineWidth',2);
    xlim(axSZ,xLimits);
    ylabel(axSZ,'Frequency');
    title(axSZ,'CWT Power Spectrum of SZ');

    addAnalysisRectangles(axSZ,regionTimes);

    %% NZ time-frequency representation

    axNZ = nexttile(tl,tileNumbers(3));

    imagesc(axNZ,relative_t,1:120,TF_NZ);
    axis(axNZ,'xy');
    xline(axNZ,0,'--r','LineWidth',2);
    xlim(axNZ,xLimits);
    ylabel(axNZ,'Frequency');
    title(axNZ,'CWT Power Spectrum of NZ');

    if showXLabel
        xlabel(axNZ,'Time (s)');
    end

    addAnalysisRectangles(axNZ,regionTimes);
end

%% ========================================================================
%% Local function: Add pre-ictal and ictal rectangles
%% ========================================================================

function addAnalysisRectangles(ax,regionTimes)

    preStart = regionTimes(1);
    onset = regionTimes(2);
    postEnd = regionTimes(3);

    yl = ylim(ax);

    % Lock the current vertical limits before adding rectangles. Otherwise,
    % MATLAB may recalculate the automatic limits after the rectangles are
    % added, causing their top and bottom borders to fall outside the axes.
    ylim(ax,yl);

    rectangle( ...
        ax, ...
        'Position',[preStart,yl(1),onset-preStart,yl(2)-yl(1)], ...
        'EdgeColor','k', ...
        'LineWidth',2);

    rectangle( ...
        ax, ...
        'Position',[onset,yl(1),postEnd-onset,yl(2)-yl(1)], ...
        'EdgeColor','r', ...
        'LineWidth',2);
end

function [TF] = tfa_morlet(td, fs, fmin, fmax, fstep)
%tfa_morlet: time frequency analysis using Morlet Wavelet.
%   [TF] = tfa_morlet(td, fs, fmin, fmax, fstep) returns the time-frequency table
%   calculated by using the Morlet Wavelet, where td is the input temporal data,
%   fs is the sampling rate, [fmin:fstep:fmax] constitute the resulted frequency
%   resolution.
%   
%td = filter_2sIIR(EEG,[1 120],fs,6,'bandpass');

TF = [];
for fc=fmin:fstep:fmax
    MW = MorletWavelet(fc/fs);  % calculate the Morlet Wavelet by giving the central freqency
    MWHL = (length(MW)-1)/2;    % half length of the Morlet Wavelet
    
    cr = conv(td, MW);
    
    cr = cr(MWHL+1:length(cr)-MWHL);
    
    TF = [TF; abs(cr)];
end
end
% % e.g.,
% % temp= tfa_morlet(td, 1000, 1, 55, 1);


function [MW] = MorletWavelet(fc)
%MorletWavelet: Morlet wavelet.
%   [MW] = MorletWavelet(fc) returns coefficients of 
%   the Morlet wavelet, where fc is the central frequency.
%   
%   MW(fc,t) = A * exp(-t^2/(2*sigma_t^2)) * exp(2i*PI*fc*t)
%            = A * exp(t*(t/(-2*sigma_t^2)+2i*PI*fc))
%   A = 1/(sigma_t*PI^0.5)^0.5,
%   sigma_t = 1/(2*PI*sigma_f)
%   sigma_f = fc/F_RATIO
%
%   The effective support of this wavelet is determined by fc and two constants,
%   fc/sigma_f and Z_alpha/2.



% Compute values of the Morlet wavelet.

F_RATIO = 7;    % frequency ratio (number of cycles): fc/sigma_f, should be greater than 5
Zalpha2 = 3.3;  % value of Z_alpha/2, when alpha=0.001

sigma_f = fc/F_RATIO;
sigma_t = 1/(2*pi*sigma_f);
A = 1/sqrt(sigma_t*sqrt(pi));
max_t = ceil(Zalpha2 * sigma_t);

t = -max_t:max_t;

%MW = A * exp((-t.^2)/(2*sigma_t^2)) .* exp(2i*pi*fc*t);
v1 = 1/(-2*sigma_t^2);
v2 = 2i*pi*fc;
MW = A * exp(t.*(t.*v1+v2));

end

