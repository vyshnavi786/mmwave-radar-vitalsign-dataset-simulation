function [x_heart, f_heart_inst] = generate_heartbeat(t, HR0_bpm, HR_drift_amp_bpm, HR_drift_freq_hz, A_heart_mm)
% GENERATE_HEARTBEAT Generates a synthetic heartbeat-induced chest-wall
% displacement waveform.

f0 = HR0_bpm / 60;
df = HR_drift_amp_bpm / 60;

f_heart_inst = f0 + df * sin(2*pi*HR_drift_freq_hz*t);

theta_heart = 2*pi*cumtrapz(t, f_heart_inst);

shape = 0.7*sin(theta_heart) + 0.3*sin(2*theta_heart - pi/3);
shape = shape / max(abs(shape));        % normalize peak-to-peak shape

x_heart = A_heart_mm * shape;

end
