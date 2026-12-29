function cube = read_dca1000_bin(file, num_rx, num_chirps, num_samples, adc_scale)
% READ_DCA1000_BIN Decodes one raw .bin file into the complex ADC radar cube.
%
% File layout (written by phase4_export_dataset.m):
%   per chirp: [Rx1 samples][Rx2 samples]...[RxN samples]
%   int16 values packed in groups of four: I(a) I(b) Q(a) Q(b)
%   where a, b are consecutive ADC samples.
%
% Inputs:
%   file        - path to the .bin file
%   num_rx      - number of receive channels (4)
%   num_chirps  - number of chirps in the file ([] = work it out from the file size)
%   num_samples - ADC samples per chirp (64)
%   adc_scale   - counts per unit amplitude (from Metadata/radar_config.json);
%                 use 1 to get raw integer counts
%
% Output:
%   cube - complex array [num_rx x num_chirps x num_samples]

fid = fopen(file, 'rb');
if fid < 0
    error('Cannot open %s', file);
end
raw = fread(fid, inf, 'int16=>double');
fclose(fid);

per_chirp = 2 * num_rx * num_samples;          % int16 values per chirp
if isempty(num_chirps)
    num_chirps = numel(raw) / per_chirp;
end
if numel(raw) ~= per_chirp * num_chirps || mod(num_chirps, 1) ~= 0
    error('%s holds %d int16 values, expected %d (%d chirps x %d Rx x %d samples x 2).', ...
          file, numel(raw), per_chirp*num_chirps, num_chirps, num_rx, num_samples);
end

G = reshape(raw, 4, [], num_chirps);                              % [4 x groups x chirps]
I = reshape(G(1:2, :, :), num_samples*num_rx, num_chirps);
Q = reshape(G(3:4, :, :), num_samples*num_rx, num_chirps);
M = (I + 1j*Q) / adc_scale;                                       % [Ns*Rx x chirps]

P    = reshape(M, num_samples, num_rx, num_chirps);               % [Ns x Rx x chirps]
cube = permute(P, [2 3 1]);                                       % [Rx x chirps x Ns]

end
