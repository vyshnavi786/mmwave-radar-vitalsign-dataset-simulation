function x_sway = generate_sway(t, A_sway_mm, f_sway_hz, seed)
% GENERATE_SWAY Generates a low-frequency body-sway / posture-drift
% displacement component representing continuous involuntary slow
% movement of a resting subject (e.g. gentle rocking / postural drift).
%
% Inputs:
%   t          - time vector (seconds)
%   A_sway_mm  - overall sway displacement amplitude (mm)
%   f_sway_hz  - nominal/reference frequency for the sway motion (Hz);
%                component frequencies are spread from 0.5x to 3x this
%                value
%   seed       - RNG seed for reproducibility (optional)
%
% Output:
%   x_sway     - body sway displacement waveform (mm)

if nargin >= 4 && ~isempty(seed)
    rng(seed);
end

num_components = 5;

% Spread base frequencies across a wider band (1x to 6x f_sway_hz),
% then jitter each one slightly for a natural, non-periodic look
base_freqs = linspace(1.0, 6.0, num_components) * f_sway_hz;

% Equal amplitude weights so no single tone dominates the waveform
weights = ones(1, num_components) / num_components;

x_sway = zeros(size(t));
for k = 1:num_components
    f_k   = base_freqs(k) * (0.85 + 0.3*rand());   % +/-15% random jitter
    phi_k = 2*pi*rand();                            % random phase
    a_k   = A_sway_mm * weights(k);
    x_sway = x_sway + a_k * sin(2*pi*f_k*t + phi_k);
end

end
