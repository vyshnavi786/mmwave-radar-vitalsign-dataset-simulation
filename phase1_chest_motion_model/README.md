# Phase 1 — Physiological Chest-Wall Motion Modeling

MATLAB code implementing **Phase 1** of the proposed simulation framework
(Physiological Modeling), matching the system architecture and equations
described in the project report/PPT.

## Files

| File | Purpose |
|---|---|
| `generate_respiration.m` | Generates `x_resp(t)` via phase integration of a slowly time-varying respiration rate (RR 10–30 bpm). |
| `generate_heartbeat.m` | Generates `x_heart(t)` — non-sinusoidal (fundamental + 2nd harmonic) heartbeat displacement (HR 50–120 bpm). |
| `generate_sway.m` | Generates `x_sway(t)` — low-frequency body-sway drift via filtered white noise. |
| `generate_chest_motion_sample.m` | Combines the three components: `x(t) = x_resp(t) + x_heart(t) + x_sway(t)`, randomizing physiological parameters per sample. |
| `phase1_main_generate_dataset.m` | Main script — generates **100 chest-motion samples**, saves the dataset + ground-truth log, and plots one example. |

## How to run

1. Put all `.m` files in the same MATLAB folder (or add to path).
2. Open and run `phase1_main_generate_dataset.m`.
3. Outputs are written to a new `dataset_output/` folder:
   - `phase1_chest_motion_dataset.mat` — struct array of 100 samples, each with `t`, `x_resp`, `x_heart`, `x_sway`, `x_total`, instantaneous rates, and nominal RR/HR.
   - `phase1_ground_truth.csv` — a flat table (SampleID, RR_bpm, HR_bpm, A_resp_mm, A_heart_mm) for later labeling/validation.

## Core equations implemented

```
θ(t)       = ∫ 2π f(t) dt                         (phase integration)
x_resp(t)  = A_resp · sin(θ_resp(t))               A_resp ∈ [4, 12] mm
x_heart(t) = A_heart · [0.7 sin(θ_h) + 0.3 sin(2θ_h − π/3)]   A_heart ∈ [0.2, 0.5] mm
x_sway(t)  = low-pass filtered noise, scaled to A_sway ∈ [0.5, 3] mm
x(t)       = x_resp(t) + x_heart(t) + x_sway(t)
```

RR and HR are given a slow drift (`RR_drift_amp_bpm`, `HR_drift_amp_bpm`) to
avoid an unrealistic perfectly-constant rate — this represents natural
breath-to-breath / beat-to-beat rate variability (HRV-like behavior).

## Notes / possible refinements

- The heartbeat shape here uses a 2-harmonic approximation for a
  non-sinusoidal look. If you want higher physiological fidelity (matching
  Related Works §2.2.1 — Fan & Deng 2024), this can later be replaced with a
  full piecewise multi-phase cardiac model (atrial systole → isovolumetric
  contraction → ejection → isovolumetric relaxation → filling).
- No MATLAB toolboxes are required (no Signal Processing / Statistics
  Toolbox) — everything uses base MATLAB functions (`cumtrapz`, `randn`,
  `rand`, `rng`), so it should run on a plain MATLAB install.
- `params` in `phase1_main_generate_dataset.m` is the single place to tune
  all ranges/amplitudes for later experiments.

## Next step (Phase 2)

Feed `sample.x_total` (the combined displacement `x(t)`) into the 77 GHz
FMCW radar-physics simulation:
```
R(t)      = R0 + x(t)
f_beat(t) = 2·B·R(t) / (c·T_chirp)
φ(t)      = 4π·R(t) / λ
s(t)      = exp(j·φ(t))
```
This will be built next as Phase 2 of the pipeline.
