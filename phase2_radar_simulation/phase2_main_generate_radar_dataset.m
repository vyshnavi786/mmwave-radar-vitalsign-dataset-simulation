%% PHASE 2 - 77 GHz FMCW RADAR-PHYSICS SIMULATION
% Converts every Phase 1 chest-wall displacement sample x(t) into a
% simulated 77 GHz FMCW radar baseband signal (4-channel Rx), following
% R(t) = R0 + x(t), f_beat(t) = 2*B*R(t)/(c*T_chirp), phi(t) = 4*pi*R(t)/lambda.

clear; clc; close all;

load('dataset_output/phase1_chest_motion_dataset.mat', 'dataset', 'params');

%% --- 77 GHz radar configuration (TI IWR1443-class parameters) ---
radar_params.c       = 3e8;          % speed of light (m/s)
radar_params.fc      = 77e9;         % radar carrier frequency (Hz)
radar_params.lambda  = radar_params.c / radar_params.fc;   % wavelength (m), ~3.9 mm
radar_params.B       = 4e9;          % chirp bandwidth (Hz)
radar_params.T_chirp = 40e-6;        % chirp duration (s)
radar_params.R0      = 0.5;          % baseline radar-to-subject distance (m)
radar_params.num_rx  = 4;            % number of receive channels
radar_params.d_rx    = radar_params.lambda / 2;   % Rx element spacing (m)

fprintf('Radar wavelength (lambda) = %.4f mm\n', radar_params.lambda*1000);

%% --- Generate radar signal for every Phase 1 sample ---
num_samples = numel(dataset);
radar_dataset = struct([]);

ground_truth = table('Size', [num_samples 8], ...
    'VariableTypes', {'double','double','double','double','double','double','double','double'}, ...
    'VariableNames', {'SampleID','RR_bpm','HR_bpm','R0_m','Rx_angle_deg', ...
                       'MeanBeatFreq_kHz','PhaseRange_rad','RangeVariation_mm'});

for i = 1:num_samples
    s1 = dataset(i).sample;
    radar_sample = simulate_radar_signal(s1.t, s1.x_total, radar_params, i);

    radar_dataset(i).radar          = radar_sample;
    radar_dataset(i).RR_nominal_bpm = s1.RR_nominal_bpm;
    radar_dataset(i).HR_nominal_bpm = s1.HR_nominal_bpm;

    ground_truth.SampleID(i)          = i;
    ground_truth.RR_bpm(i)            = s1.RR_nominal_bpm;
    ground_truth.HR_bpm(i)            = s1.HR_nominal_bpm;
    ground_truth.R0_m(i)              = radar_params.R0;
    ground_truth.Rx_angle_deg(i)      = radar_sample.theta_deg;
    ground_truth.MeanBeatFreq_kHz(i)  = mean(radar_sample.f_beat)/1e3;
    ground_truth.PhaseRange_rad(i)    = max(radar_sample.phi) - min(radar_sample.phi);
    ground_truth.RangeVariation_mm(i) = (max(radar_sample.R) - min(radar_sample.R))*1000;
end

fprintf('Generated radar signals for %d samples.\n', num_samples);

%% --- Save Phase 2 output ---
if ~exist('dataset_output', 'dir')
    mkdir('dataset_output');
end
save('dataset_output/phase2_radar_dataset.mat', 'radar_dataset', 'radar_params', '-v7.3');
fprintf('Saved -> dataset_output/phase2_radar_dataset.mat\n');

writetable(ground_truth, 'dataset_output/phase2_ground_truth.csv');
fprintf('Saved -> dataset_output/phase2_ground_truth.csv\n');

%% --- Visualize one example radar signal ---
example = radar_dataset(1);
t = dataset(1).sample.t;

figure('Color','w', 'Name','Phase 2: Example Radar Signal', 'Position',[100 100 950 650]);

subplot(3,1,1);
plot(t, (example.radar.R - radar_params.R0)*1000); grid on;
title('Instantaneous Range Variation:  R(t) - R0');
ylabel('mm');

subplot(3,1,2);
plot(t, example.radar.phi); grid on;
title('Round-Trip Phase  \phi(t)');
ylabel('rad');

subplot(3,1,3);
plot(t, real(example.radar.s(1,:)), 'b'); hold on;
plot(t, imag(example.radar.s(1,:)), 'r'); grid on;
legend('I (real)','Q (imag)');
title('Complex Baseband Signal s(t) - Rx Channel 1');
xlabel('Time (s)');

sgtitle(sprintf('Phase 2: RR = %d bpm, HR = %d bpm, Rx angle = %.1f deg', ...
    example.RR_nominal_bpm, example.HR_nominal_bpm, example.radar.theta_deg));
