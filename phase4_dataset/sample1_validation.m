%% ========================================================================
%% PHASE 4: ISOLATED SAMPLE 001 MULTI-SCENARIO VALIDATION ENGINE (UNIVERSITY STANDARD)
%% ========================================================================
% Author: Vyshnavi B (Roll No: AM.EN.P2BAI25015)
% Scope: 3D ADC Radar Cube Processing & Kasa Circle Fit Validation for Sample 1

clear; clc; close all;

%% 1. PATH CONFIGURATION & METADATA LOADING
root_dir = 'D:\main project\minor\dataset';
p1_file  = fullfile(root_dir, 'phase1_chest_motion_model', 'dataset_output', 'phase1_chest_motion_dataset.mat');
p3_dir   = fullfile(root_dir, 'phase3_impairments', 'dataset_output', 'phase3');
out_root = fullfile(root_dir, 'mmwave_radar_dataset_v2');

meta_dir = fullfile(out_root, 'Metadata');
json_file = fullfile(meta_dir, 'radar_config.json');

if ~exist(json_file, 'file')
    error('radar_config.json കണ്ടെത്താനായില്ല! ദയവായി ആദ്യം എക്സ്പോർട്ടർ സ്ക്രിപ്റ്റ് റൺ ചെയ്യുക.');
end

% Load JSON configurations and Phase 1 ground truth
cfg = jsondecode(fileread(json_file));
load(p1_file, 'dataset');

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
num_cat = numel(categories);
target_sample = 1; % സാമ്പിൾ 001 മാത്രം ടാർഗെറ്റ് ചെയ്യുന്നു

% Fetch true ground truth vital signs from Phase 1
gt_rr = dataset(target_sample).sample.RR_nominal_bpm;
gt_hr = dataset(target_sample).sample.HR_nominal_bpm;

% Create a new isolated CSV sheet for Sample 1 Validation Data
isolated_csv_path = fullfile(meta_dir, 'sample_1_cross_scenario_validation.csv');
fid_csv = fopen(isolated_csv_path, 'w');
fprintf(fid_csv, 'ScenarioID,ScenarioName,SampleID,GT_RR_bpm,Est_RR_bpm,GT_HR_bpm,Est_HR_bpm,Displacement_MAE_mm\n');
fclose(fid_csv);

fprintf('\n====================================================================\n');
fprintf('     INITIALIZING 3D RADAR CUBE CROSS-VALIDATION FOR SAMPLE 001     \n');
fprintf('====================================================================\n');
fprintf('PARAMETER           | GROUND TRUTH | EXTRACTED RADAR VALUE (SCENARIO-WISE)\n');
fprintf('--------------------------------------------------------------------\n');

%% 2. CORE PROCESSING LOOP (SAMPLE 1 ONLY ACROSS 9 SCENARIOS)
for c = 1:num_cat
    folder = sprintf('%02d_%s', c, categories{c});
    
    % Load Phase 3 backup displacement matrices to find exact truth
    S = load(fullfile(p3_dir, sprintf('phase3_%02d_%s.mat', c, categories{c})), 'x_extra_all');
    
    % Target specific 4MB binary file
    bin_file = fullfile(out_root, 'Raw_Bin', folder, sprintf('sample_%03d.bin', target_sample));
    
    if ~exist(bin_file, 'file')
        fprintf('[🔴 SKIPPED] %s: sample_001.bin file missing.\n', categories{c});
        continue;
    end
    
    %% Step A: Read DCA1000 Interleaved Streams & Shape 3D Radar Cube
    fid = fopen(bin_file, 'rb');
    raw = fread(fid, inf, 'int16=>double');
    fclose(fid);
    
    G = reshape(raw, 4, [], cfg.NumChirps); 
    I = reshape(G(1:2, :, :), cfg.Ns * cfg.NumRx, cfg.NumChirps);
    Q = reshape(G(3:4, :, :), cfg.Ns * cfg.NumRx, cfg.NumChirps);
    M = (I + 1j*Q) / cfg.AdcScale; 
    
    P = reshape(M, cfg.Ns, cfg.NumRx, cfg.NumChirps);
    cube = permute(P, [2 3 1]); % Dimensions: [4 Rx Channels x 4001 Chirps x 64 Range Bins]
    
    %% Step B: Range FFT & Target Identification Layer
    X = fft(squeeze(cube(1, :, :)), [], 2); % Range FFT on Rx Antenna 1
    power_profile = sum(abs(X(:, 2:cfg.Ns/2)).^2, 1);
    [~, strongest_bin_idx] = max(power_profile);
    b = strongest_bin_idx + 1; % Target range bin tracking column
    z = X(:, b);
    
    %% Step C: Suppress Clutter Offset via Kasa Least-Squares Circle Fit
    x_coor = real(z(:)); y_coor = imag(z(:));
    A_mat = [2*x_coor, 2*y_coor, ones(size(x_coor))];
    b_vec = x_coor.^2 + y_coor.^2;
    circle_params = A_mat \ b_vec;
    center_offset = circle_params(1) + 1i*circle_params(2);
    
    z_cleaned = z - center_offset; % Suppress Debris Clutter Vectors
    
    %% Step D: Phase Demodulation & Millimeter Conversion Mapping
    x_rec = (cfg.lambda / (4*pi)) * unwrap(angle(z_cleaned)) * 1000; % Reconstructed displacement in mm
    
    % Truth alignment profiles
    x_true = (dataset(target_sample).sample.x_total(1:cfg.DEC:end) + double(S.x_extra_all(target_sample, 1:cfg.DEC:end))).';
    e_displacement = (x_rec - mean(x_rec)) - (x_true - mean(x_true));
    mae_mm = mean(abs(e_displacement)); % Mean Absolute Displacement Error
    
    %% Step E: Vital Sign Rate Estimation (Hann Windowed Zero-Padded FFT)
    est_rr = estimate_rate_hann(x_rec, cfg.ChirpRateHz, [6 36]);
    est_hr = estimate_rate_hann(x_rec, cfg.ChirpRateHz, [40 140]);
    
    %% 3. APPEND METRICS LOG TO ISOLATED CSV SHEET
    fid_csv = fopen(isolated_csv_path, 'a');
    fprintf(fid_csv, '%d,%s,%d,%d,%.2f,%d,%.2f,%.4f\n', ...
            c, categories{c}, target_sample, gt_rr, est_rr, gt_hr, est_hr, mae_mm);
    fclose(fid_csv);
    
    %% 4. PRINT LIVE STRUCTURED PERFORMANCE MATRIX LINES
    fprintf('Scen %02d (%-18s) | RR Truth: %2d BPM -> Radar: %4.1f BPM | HR Truth: %3d BPM -> Radar: %5.1f BPM | MAE: %.4f mm\n', ...
            c, categories{c}, gt_rr, est_rr, gt_hr, est_hr, mae_mm);
end

disp('--------------------------------------------------------------------');
disp('>>> COMPLETE COMPREHENSIVE SAMPLE 001 CROSS-VALIDATION SUCCESSFUL!');
disp(['Master spreadsheet available here: ', isolated_csv_path]);
disp('====================================================================');
