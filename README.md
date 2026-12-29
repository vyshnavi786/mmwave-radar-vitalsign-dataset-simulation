# Simulation-Based Radar Dataset Generation for Contactless Vital-Sign Monitoring Using High-Frequency mmWave FMCW Radar

M.Tech Minor Thesis (Biomedical Engineering and Artificial Intelligence)
Amrita Vishwa Vidyapeetham, Amritapuri Campus, August 2026

**Author:** Vyshnavi B (AM.EN.P2BAI25015)

## Overview
A simulation-based framework that generates categorized synthetic 77 GHz FMCW radar datasets for contactless vital-sign monitoring (respiration and heartbeat), including realistic disturbance conditions and hardware-format output.

## Pipeline
1. Physiological chest-wall motion modeling
2. 77 GHz FMCW radar-physics simulation
3. Real-world impairments (noise, low SNR, body sway, motion, multipath, clutter)
4. Hardware-format output (ADC radar cube, 16-bit quantization, DCA1000-style packing, ground-truth CSV)

![System Architecture](figures/system_architecture.png)

## Repository structure
- `report/` - thesis report (PDF, Word, LaTeX source)
- `figures/` - architecture and flow diagrams
- `src/` - simulation code

## Build the report from LaTeX
```
cd report/latex
pdflatex report.tex   # run 2-3 times
```
