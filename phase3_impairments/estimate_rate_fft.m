function rate_bpm = estimate_rate_fft(x, fs, band_hz)
% ESTIMATE_RATE_FFT Estimates the dominant physiological rate (in bpm)
% present in a signal within a given frequency band, using zero-padded
% FFT peak detection.
%
% Inputs:
%   x        - input signal (already band-limited/filtered), row/column vector
%   fs       - sampling frequency (Hz)
%   band_hz  - [f_low f_high] frequency band to search for the peak (Hz)
%
% Output:
%   rate_bpm - estimated rate in beats/breaths per minute (NaN if no
%              energy found in the requested band)

N = length(x);

% Zero-pad for finer frequency resolution when locating the FFT peak
nfft = 2^nextpow2(N*4);

X = abs(fft(x - mean(x), nfft));
f = (0:nfft-1) * (fs/nfft);

half = 1:floor(nfft/2);
f = f(half);
X = X(half);

band_idx = (f >= band_hz(1)) & (f <= band_hz(2));

if ~any(band_idx)
    rate_bpm = NaN;
    return;
end

band_freqs = f(band_idx);
band_mag   = X(band_idx);

[~, rel_idx] = max(band_mag);
peak_freq = band_freqs(rel_idx);

rate_bpm = peak_freq * 60;

end
