# Simulation-Based mmWave FMCW Radar Dataset for Contactless Vital-Sign Monitoring

Synthetic 77 GHz FMCW radar recordings (IWR1443-class, DCA1000-style raw output) of a person's
chest-wall motion (respiration + heartbeat + body sway), generated with a four-phase simulation
pipeline and corrupted with nine real-world impairment categories.

Author: Vyshnavi B (AM.EN.P2BAI25015), M.Tech Biomedical Engineering and AI,
Amrita Vishwa Vidyapeetham.

## Folder layout

```
mmwave_radar_dataset_v2/
├── README.md                       this file
├── Raw_Bin/
│   ├── 01_Normal/                  sample_001.bin ... sample_100.bin
│   ├── 02_Noise/
│   ├── 03_LowSNR/
│   ├── 04_BodySway/
│   ├── 05_SuddenMotion/
│   ├── 06_Multipath/
│   ├── 07_Clutter/
│   ├── 08_DebrisAttenuation/
│   └── 09_Combined/
├── Plots/                          one image per recording, same folder names as Raw_Bin
├── Metadata/
│   ├── radar_config.json           radar, ADC and file-format settings (machine readable)
│   ├── radar_config.txt            the same, human readable
│   ├── master_ground_truth.csv     900 rows: labels, impairment parameters, file paths
│   ├── validation_report.csv       900 rows: values measured back from the .bin files
│   └── validation_summary.csv      one row per category
├── phase4_validation_summary.png
└── phase4_sample1_all_categories.png
```

900 recordings = 9 categories x 100 recordings. Recording `k` of every category is built from the same
simulated person (same RR, HR, chest motion), so categories can be compared one-to-one.

## Raw `.bin` format

| Item | Value |
|---|---|
| Data type | int16, little-endian |
| Cube | 4 Rx x 4001 chirps x 64 ADC samples (complex I/Q) |
| Order inside a chirp | Rx1 samples, then Rx2, Rx3, Rx4 |
| Packing | groups of four int16: `I(a) I(b) Q(a) Q(b)` for consecutive samples a, b |
| File size | 4,097,024 bytes |
| Scale | `value_in_units = int16 / AdcScale` (AdcScale is in `radar_config.json`) |
| Units | normalized: the chest echo at the baseline distance has amplitude 1.0 before impairments |

The packing follows the layout used by TI's DCA1000 post-processing example. Check it against TI's
official script before claiming byte-level compatibility with data captured on real hardware.

Read a file in MATLAB:

```matlab
cfg  = jsondecode(fileread('Metadata/radar_config.json'));
cube = read_dca1000_bin('Raw_Bin/01_Normal/sample_001.bin', cfg.NumRx, cfg.NumChirps, cfg.Ns, cfg.AdcScale);
% cube is complex [Rx x chirps x samples]
```

## Radar settings

| Parameter | Value |
|---|---|
| Carrier frequency | 77 GHz (wavelength 3.896 mm) |
| Chirp bandwidth / duration | 4 GHz / 40 us (slope 100 MHz/us) |
| ADC | 64 samples per chirp at 2.5 MHz |
| Chirp rate | 200 chirps/s, 20 s per recording |
| Receive channels | 4, half-wavelength spacing |
| Beat frequency | 666.7 kHz per metre of range |

## Categories

| Folder | What is applied |
|---|---|
| 01_Normal | no impairment (reference) |
| 02_Noise | receiver noise, SNR 15 to 30 dB |
| 03_LowSNR | receiver noise, SNR -5 to 15 dB |
| 04_BodySway | strong slow body sway, 4 to 10 mm |
| 05_SuddenMotion | 1 to 3 transient body movements, 5 to 20 mm |
| 06_Multipath | 1 to 3 delayed, attenuated reflections that also follow the chest |
| 07_Clutter | static clutter (0.5 to 2.0 x echo) plus hardware DC leakage |
| 08_DebrisAttenuation | echo attenuated to 0.15 to 0.40 under rubble, fixed receiver noise floor |
| 09_Combined | all of the above together |

SNR is always defined against the unattenuated echo. For debris recordings the effective SNR of the
vital-sign echo is `SNR_ref + 20 log10(attenuation)`; both are in `master_ground_truth.csv`.

## `master_ground_truth.csv` columns

`RowID, BaseSampleID, Category, RR_bpm, HR_bpm, R0_m, Rx_angle_deg, SNR_ref_dB, SNR_eff_dB, SNR_meas_dB,
Attenuation, ExtraSway_mm, NumMotionEvents, NumMultipath, ClutterAmp, DCLeak, BinaryFile, BinaryBytes,
ClippedCount, PlotFile`

RR and HR are the nominal rates used to generate the chest motion (breaths and beats per minute).
`ClippedCount` is the number of int16 samples that hit full scale and must be 0.

## Validation

`Metadata/validation_report.csv` and `validation_summary.csv` are produced by `phase4_validate_dataset.m`,
which reads the `.bin` files back, finds the chest range bin, recovers the displacement and estimates
RR and HR. Nothing is rescaled to the truth. Hard categories (low SNR, sudden motion, combined) are
expected to show lower success rates.

## Known limitations

- Simulation only: no real human or real radar data. Ground truth is the simulated physiology.
- One person per recording (single target).
- The slow-time signal of every impairment is applied inside the target range bin; clutter, DC leakage
  and multipath are not spread over other range bins.
- Chirp rate is 200 chirps/s (slow-time decimated from 1000 Hz to keep the dataset about 3.7 GB), so very
  fast movements in `05_SuddenMotion` and `09_Combined` partly alias in phase.
- Amplitudes are normalized, not calibrated volts.
- Respiration and heartbeat follow simplified models (phase-integrated sine, fundamental plus second
  harmonic for the heart).
