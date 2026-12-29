%% PHASE 3 - CATEGORIZED REAL-WORLD IMPAIRMENT DATASET
% Applies 9 impairment categories to all 100 Phase 2 radar signals
% (9 x 100 = 900 signals, all 4 Rx channels kept):
%   Normal, Noise, LowSNR, BodySway, SuddenMotion, Multipath, Clutter,
%   DebrisAttenuation, Combined
%
% Outputs (dataset_output/):
%   phase3/phase3_XX_<Category>.mat   one file per category
%   phase3_ground_truth.csv           900-row label / parameter log
%   phase3_iq_preview.png             I/Q constellation of sample 1, all categories
%
% Close phase3_ground_truth.csv in Excel before re-running.
% Needs about 0.6 GB of free disk space and a few minutes to run.

clear; clc; close all;

%% --- Locate Phase 1 / Phase 2 data (local folder first, then D: drive) ---
p1 = 'dataset_output/phase1_chest_motion_dataset.mat';
p2 = 'dataset_output/phase2_radar_dataset.mat';
if ~exist(p1, 'file')
    p1 = 'D:\main project\minor\phase1_chest_motion_model\dataset_output\phase1_chest_motion_dataset.mat';
end
if ~exist(p2, 'file')
    p2 = 'D:\main project\minor\phase2_radar_simulation\dataset_output\phase2_radar_dataset.mat';
end
if ~exist(p1, 'file') || ~exist(p2, 'file')
    error('Phase 1 / Phase 2 .mat files not found. Check the folder paths.');
end

load(p1, 'dataset');
load(p2, 'radar_dataset', 'radar_params');

num_samples = numel(radar_dataset);
t  = dataset(1).sample.t;
N  = numel(t);
fs = round(1/(t(2) - t(1)));
num_rx = radar_params.num_rx;

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
num_cat = numel(categories);

out_dir = 'dataset_output/phase3';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Preallocate the ground-truth log ---
total = num_cat * num_samples;
GlobalID = zeros(total,1);   BaseSampleID = zeros(total,1);
Category = strings(total,1);
RR_bpm = zeros(total,1);     HR_bpm = zeros(total,1);
R0_m = zeros(total,1);       Rx_angle_deg = zeros(total,1);
SNR_ref_dB = nan(total,1);   SNR_eff_dB = nan(total,1);   SNR_meas_dB = nan(total,1);
Attenuation = ones(total,1); ExtraSway_mm = zeros(total,1);
NumMotionEvents = zeros(total,1); NumMultipath = zeros(total,1);
ClutterAmp = zeros(total,1); DCLeak = zeros(total,1);
SignalFile = strings(total,1);

%% --- Generate every category ---
row = 0;
for c = 1:num_cat
    category_name = categories{c};
    signals     = complex(zeros(num_samples, num_rx, N, 'single'));
    x_extra_all = zeros(num_samples, N, 'single');
    file_name   = sprintf('phase3_%02d_%s.mat', c, category_name);

    for i = 1:num_samples
        seed = 1000*c + i;
        [s_out, x_extra, info] = apply_impairment(radar_dataset(i).radar, t, radar_params, category_name, seed);

        signals(i,:,:)   = reshape(single(s_out), 1, num_rx, N);
        x_extra_all(i,:) = single(x_extra);

        row = row + 1;
        GlobalID(row)     = row;
        BaseSampleID(row) = i;
        Category(row)     = category_name;
        RR_bpm(row)       = dataset(i).sample.RR_nominal_bpm;
        HR_bpm(row)       = dataset(i).sample.HR_nominal_bpm;
        if isfield(radar_dataset(i).radar, 'R0')
            R0_m(row) = radar_dataset(i).radar.R0;
        else
            R0_m(row) = radar_params.R0;
        end
        Rx_angle_deg(row) = radar_dataset(i).radar.theta_deg;
        SNR_ref_dB(row)   = info.SNR_ref_dB;
        SNR_eff_dB(row)   = info.SNR_eff_dB;
        SNR_meas_dB(row)  = info.SNR_meas_dB;
        Attenuation(row)  = info.Attenuation;
        ExtraSway_mm(row) = info.ExtraSway_mm;
        NumMotionEvents(row) = info.NumMotionEvents;
        NumMultipath(row) = info.NumMultipath;
        ClutterAmp(row)   = info.ClutterAmp;
        DCLeak(row)       = info.DCLeak;
        SignalFile(row)   = file_name;
    end

    save(fullfile(out_dir, file_name), 'signals', 'x_extra_all', 't', 'fs', 'category_name', '-v7.3');
    fprintf('[%d/%d] %-18s saved -> %s\n', c, num_cat, category_name, file_name);
end

%% --- Save the ground-truth CSV ---
T_gt = table(GlobalID, BaseSampleID, Category, RR_bpm, HR_bpm, R0_m, Rx_angle_deg, ...
    SNR_ref_dB, SNR_eff_dB, SNR_meas_dB, Attenuation, ExtraSway_mm, ...
    NumMotionEvents, NumMultipath, ClutterAmp, DCLeak, SignalFile);
writetable(T_gt, 'dataset_output/phase3_ground_truth.csv');
fprintf('\nSaved %d-row log -> dataset_output/phase3_ground_truth.csv\n', total);

%% --- Preview: I/Q constellation of Sample 1 in every category ---
% Normal echo = a circle centred on the origin. Clutter / DC leakage shift the
% centre, noise fuzzes the ring, multipath distorts it, debris shrinks it.
fig = figure('Color','w', 'Name','Phase 3: I/Q Constellation per Category', ...
             'Position',[60 60 1050 880]);
for c = 1:num_cat
    category_name = categories{c};
    s_out = apply_impairment(radar_dataset(1).radar, t, radar_params, category_name, 1000*c + 1);
    z = s_out(1, 1:5:end);                       % channel 1, every 5th sample

    subplot(3, 3, c);
    plot(real(z), imag(z), '.', 'MarkerSize', 3);
    hold on; plot(0, 0, 'r+', 'MarkerSize', 8, 'LineWidth', 1.2);
    axis equal; grid on;
    title(category_name);
    xlabel('I'); ylabel('Q');
end
sgtitle('Sample 1 - I/Q plane (red + = origin)');
exportgraphics(fig, 'dataset_output/phase3_iq_preview.png', 'Resolution', 130);
fprintf('Saved preview -> dataset_output/phase3_iq_preview.png\n');
