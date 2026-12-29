%% PHASE 2 - TX vs RX SIGNAL COMPARISON (one sample)
%  For one sample, this script:
%   1) Plots the ACTUAL Tx signal and the ACTUAL Rx signal (read straight from
%      your dataset: s_tx / s_rx, or whatever your struct calls them).
%   2) Prints + saves a full parameter/characteristics comparison: carrier
%      frequency, bandwidth, chirp duration, timing/delay, beat frequency,
%      round-trip phase, and amplitude, for BOTH Tx and Rx.
%   3) Prints diagnostics (sizes, min/max) so if a plot ever comes out blank
%      again, the Command Window tells you exactly why.
%
%  Field names are guessed with fallbacks (see get_field_safe below) since I
%  can't see your exact struct layout. If you ever see a "Using default"
%  warning, run:
%     fieldnames(radar_params)
%     fieldnames(radar_dataset(1).radar)
%  and add the real name to the matching "candidates" list below.

clear; clc; close all;

load('dataset_output/phase1_chest_motion_dataset.mat', 'dataset');
load('dataset_output/phase2_radar_dataset.mat', 'radar_dataset', 'radar_params');

sample_idx = 1;
c  = 3e8;

t  = dataset(sample_idx).sample.t;
R  = radar_dataset(sample_idx).radar.R;                 % m
RR = dataset(sample_idx).sample.RR_nominal_bpm;
HR = dataset(sample_idx).sample.HR_nominal_bpm;

radar_struct = radar_dataset(sample_idx).radar;

R0     = get_field_safe(radar_params, {'R0','R_0','R0_m'}, 0.5);
fc     = get_field_safe(radar_params, {'fc','f0','carrier_freq_Hz','carrier_frequency'}, 77e9);
B      = get_field_safe(radar_params, {'B','Bandwidth','sweep_bandwidth_Hz','bandwidth_Hz'}, 4e9);
Tchirp = get_field_safe(radar_params, {'Tchirp','T_chirp','chirp_duration','chirp_duration_s'}, 20e-6);

lambda = c / fc;
tau0   = 2*R0/c;                                          % true round-trip delay (s)

% --- round-trip phase: use the stored one if present, else compute it ---
phi = get_field_safe(radar_struct, {'phi','phase','phi_t','round_trip_phase'}, []);
if isempty(phi)
    phi = 4*pi*R/lambda;
    phi_source = '(computed: 4*pi*R(t)/lambda)';
else
    phi_source = '(from dataset)';
end

% --- ACTUAL Tx signal: s_tx first, then other likely names ---
s_tx = get_field_safe(radar_struct, {'s_tx','tx_signal','Tx','s0','s_reference'}, []);
tx_is_real_data = ~isempty(s_tx);
% NOTE: if s_tx isn't in the struct, we do NOT fabricate a time-domain 77 GHz
% waveform here -- at your ~50 Hz sample rate that's billions of times below
% Nyquist for a 77 GHz carrier, so any such plot is just aliasing noise, not
% a real signal. Tx has no meaningful *baseband* I/Q on this timescale; the
% physically correct way to show it is the frequency-vs-time chirp ramp
% (Figure 1 below), which is exactly what your first run already produced.
if tx_is_real_data && ~isvector(s_tx)
    if size(s_tx,1) == length(t)
        s_tx = s_tx(:,1);
    elseif size(s_tx,2) == length(t)
        s_tx = s_tx(1,:).';
    else
        s_tx = s_tx(:,1);
    end
end
if tx_is_real_data
    s_tx = s_tx(:);
end

% --- ACTUAL Rx signal: s_rx first (this is the name your workspace showed), then others ---
s_rx = get_field_safe(radar_struct, {'s_rx','s','s_t','baseband','IQ','s_rx1'}, []);
rx_is_real_data = ~isempty(s_rx);
if ~rx_is_real_data
    s_rx = exp(1i*phi);   % reconstructed from phase, since that's what s(t) represents
end

% --- your radar has 4 Rx channels, so s_rx may be an N x 4 (or 4 x N) matrix.
%     Pick channel 1 only, oriented to match t, or the plot draws all 4 at once. ---
rx_channel = 1;
if ~isvector(s_rx)
    if size(s_rx,1) == length(t)
        s_rx = s_rx(:, rx_channel);
    elseif size(s_rx,2) == length(t)
        s_rx = s_rx(rx_channel, :).';
    else
        s_rx = s_rx(:, rx_channel);   % best guess if neither dimension matches length(t)
    end
    fprintf('s_rx was multi-channel (4-channel Rx array) -- using channel %d only.\n', rx_channel);
end
s_rx = s_rx(:);   % force column vector

% --- make sure lengths line up; if not, this is exactly why a plot goes blank ---
if tx_is_real_data && length(s_tx) ~= length(t)
    warning('phase2_tx_rx:lengthMismatchTx', ...
        'length(s_tx)=%d but length(t)=%d -- truncating to the shorter one.', length(s_tx), length(t));
    n = min(length(s_tx), length(t));
    s_tx = s_tx(1:n);
end
if tx_is_real_data
    t_tx = t(1:length(s_tx));
end

if length(s_rx) ~= length(t)
    warning('phase2_tx_rx:lengthMismatchRx', ...
        'length(s_rx)=%d but length(t)=%d -- truncating to the shorter one.', length(s_rx), length(t));
    n2 = min(length(s_rx), length(t));
    s_rx = s_rx(1:n2);
    t_rx = t(1:n2);
else
    t_rx = t;
end

fprintf('--- Diagnostics ---\n');
fprintf('s_tx: found in dataset (baseband-compatible) = %d\n', tx_is_real_data);
fprintf('s_rx: found in dataset = %d, length = %d, min|s_rx| = %.4g, max|s_rx| = %.4g\n', ...
    rx_is_real_data, length(s_rx), min(abs(s_rx)), max(abs(s_rx)));

% --- beat frequency: stored value if present, else estimate ---
f_beat = get_field_safe(radar_struct, {'f_beat','beat_freq','MeanBeatFreq_Hz','beat_frequency'}, []);
if isempty(f_beat)
    f_beat = (B/Tchirp) * tau0;
    f_beat_source = '(estimated: (B/Tchirp)*tau0)';
else
    f_beat = mean(f_beat);
    f_beat_source = '(from dataset)';
end

%% --- Figure 1: Tx signal ---
figure('Color','w','Name','Phase 2: Tx Signal','Position',[100 100 700 460]);
if tx_is_real_data
    % your struct genuinely stores a baseband-compatible Tx reference -- plot it directly
    plot(t_tx, real(s_tx), 'b', 'DisplayName','I (real)'); hold on;
    plot(t_tx, imag(s_tx), 'r', 'DisplayName','Q (imag)');
    xlabel('Time (s)'); ylabel('Amplitude');
    title(sprintf('Tx Signal (from dataset) - Sample %d: RR=%d, HR=%d', sample_idx, RR, HR));
    legend('show');
    annotate_params(gca, fc, B, Tchirp, 0, 0, 1);
else
    % s_tx not in struct -- and it shouldn't be plotted as a fake 20-second
    % 77 GHz waveform (that's billions of samples below Nyquist = pure alias
    % noise). The physically meaningful Tx view is the chirp's frequency
    % ramp over ONE chirp period (Tchirp), shown alongside the Rx ramp
    % delayed by tau0.
    tt = linspace(0, Tchirp*1.15, 2000);
    tau_display = 0.08*Tchirp;    % exaggerated delay, just so it's visible on the plot
    f_tx_ramp = fc + (B/Tchirp)*tt;                 f_tx_ramp(tt>Tchirp) = NaN;
    f_rx_ramp = fc + (B/Tchirp)*(tt-tau_display);   f_rx_ramp(tt-tau_display<0 | tt-tau_display>Tchirp) = NaN;
    plot(tt*1e6, f_tx_ramp/1e9, 'b', 'LineWidth', 2, 'DisplayName','Tx chirp'); hold on;
    plot(tt*1e6, f_rx_ramp/1e9, 'r--', 'LineWidth', 2, 'DisplayName','Rx chirp (delay exaggerated)');
    grid on;
    xlabel('Time (\mus)'); ylabel('Frequency (GHz)');
    title(sprintf('Tx vs Rx Chirp (conceptual) - Sample %d: RR=%d, HR=%d', sample_idx, RR, HR));
    legend('show','Location','northwest');
    annotate_params(gca, fc, B, Tchirp, tau0, 0, 1);
end
saveas(gcf, 'dataset_output/phase2_tx_signal.png');

%% --- Figure 2: ACTUAL Rx signal (single channel, so I/Q isn't quadrupled) ---
figure('Color','w','Name','Phase 2: Rx Signal','Position',[820 100 700 460]);
plot(t_rx, real(s_rx), 'b', 'DisplayName','I (real)'); hold on;
plot(t_rx, imag(s_rx), 'r', 'DisplayName','Q (imag)');
grid on; xlabel('Time (s)'); ylabel('Amplitude');
if rx_is_real_data
    title(sprintf('Rx Signal, Channel %d (from dataset) - Sample %d: RR=%d, HR=%d', rx_channel, sample_idx, RR, HR));
else
    title(sprintf('Rx Signal (reconstructed from phi(t)) - Sample %d: RR=%d, HR=%d', sample_idx, RR, HR));
end
legend('show');
annotate_params(gca, fc, B, Tchirp, tau0, mean(phi), mean(abs(s_rx)));
saveas(gcf, 'dataset_output/phase2_rx_signal.png');

%% --- Full parameter / characteristics comparison, printed AND saved ---
Parameter = {'Carrier frequency (fc)'; 'Bandwidth (B)'; 'Chirp duration (Tchirp)'; ...
             'Timing / delay'; 'Beat frequency'; 'Round-trip phase (range)'; 'Amplitude'; 'Extra content'};
Tx = {sprintf('%.3f GHz', fc/1e9); sprintf('%.3f GHz', B/1e9); sprintf('%.2f us', Tchirp*1e6); ...
      'reference (t = 0)'; 'N/A (not applicable to Tx)'; '0 (reference)'; '1.0 (full Tx power)'; 'none'};
Rx = {sprintf('%.3f GHz (same chirp)', fc/1e9); sprintf('%.3f GHz (same chirp)', B/1e9); ...
      sprintf('%.2f us (same chirp)', Tchirp*1e6); ...
      sprintf('delayed by tau0 = 2*R0/c = %.3f ns', tau0*1e9); ...
      sprintf('%.2f Hz %s', f_beat, f_beat_source); ...
      sprintf('%.1f -> %.1f rad %s', min(phi), max(phi), phi_source); ...
      sprintf('mean|s_rx| = %.4g (attenuated)', mean(abs(s_rx))); ...
      '+ noise / clutter / multipath (Phase 3)'};

T = table(Parameter, Tx, Rx);
fprintf('\n=== Tx vs Rx Parameter & Characteristics Comparison (Sample %d) ===\n', sample_idx);
disp(T);
writetable(T, 'dataset_output/phase2_tx_rx_comparison.csv');
fprintf('Saved table to dataset_output/phase2_tx_rx_comparison.csv\n');
fprintf('Saved plots to dataset_output/phase2_tx_signal.png and phase2_rx_signal.png\n');

fprintf('\n--- Tx vs Rx: does the frequency change, or just the phase? ---\n');
fprintf(['Tx and Rx sweep the SAME frequency band (%.2f -> %.2f GHz over %.1f us) --\n' ...
    'Rx is just Tx delayed by tau0 = %.3f ns, not a different chirp. Because of that\n' ...
    'delay, the two ARE at slightly different instantaneous frequencies at any given\n' ...
    'moment (that gap is the beat frequency, ~%.1f Hz) -- but %.1f Hz is negligible\n' ...
    'next to a %.1f GHz sweep, so "frequency barely changes" is a fair summary.\n' ...
    'What actually swings a lot is the round-trip PHASE phi(t) = 4*pi*R(t)/lambda\n' ...
    '(%.1f -> %.1f rad here) -- a few mm of chest motion is invisible in frequency\n' ...
    'terms but produces multiple radians of phase swing. That phase is what Phase 2\n' ...
    'actually uses to recover respiration/heartbeat.\n'], ...
    fc/1e9, (fc+B)/1e9, Tchirp*1e6, tau0*1e9, f_beat, f_beat, B/1e9, min(phi), max(phi));

%% --- helpers ---
function val = get_field_safe(s, candidates, default_val)
    val = default_val;
    for i = 1:numel(candidates)
        if isstruct(s) && isfield(s, candidates{i})
            val = s.(candidates{i});
            return;
        end
    end
    if isempty(default_val) || ~isstruct(s)
        return;
    end
    warning('get_field_safe:notFound', ...
        'Could not find any of these fields: %s. Using default value.', strjoin(candidates, ', '));
end

function annotate_params(ax, fc, B, Tchirp, delay, phase_val, amp_val)
    txt = sprintf(['fc = %.2f GHz\nB = %.2f GHz\nTchirp = %.2f us\n' ...
        'delay = %.3f ns\nphase = %.2f rad\namp = %.3f'], ...
        fc/1e9, B/1e9, Tchirp*1e6, delay*1e9, phase_val, amp_val);
    xl = xlim(ax); yl = ylim(ax);
    text(ax, xl(1)+0.02*range(xl), yl(2)-0.05*range(yl), txt, ...
        'VerticalAlignment','top', 'FontSize', 8.5, 'BackgroundColor',[1 1 1 0.8], ...
        'EdgeColor',[0.6 0.6 0.6]);
end
