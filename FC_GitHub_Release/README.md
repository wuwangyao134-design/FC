# Collaborative Resource Management for Green Industrial IoT: Multi-Objective Modeling and Optimization

Official MATLAB implementation for the *IEEE Internet of Things Journal* manuscript:

> **Zuoxun Wang, Wangyao Wu, and Guijuan Wang**, *"Collaborative Resource Management for Green Industrial IoT: Multi-Objective Modeling and Optimization."*

## Overview

This repository provides the reproducible simulation, ablation, global-optimality certification, and energy-model characterization pipelines for **HMD-NSGA-II** and five competing baselines (**NSGA-II**, **NSGA-III**, **MOEA/D**, **INSGA-II**, and **MODDPG**) under:

- Measured 5G RedCap uplink radio power (`Quectel RG255C`, n78 band) and CMOS dynamic computation energy ($\kappa = 10^{-28}\;\mathrm{J}\cdot\mathrm{s}^2/\mathrm{cycle}^3$, $C_{\mathrm{pu}} = 1000\;\mathrm{cycles/bit}$);
- Sampled two-state 3GPP TR 38.901 InF-DH wireless propagation with per-slot channel refreshes;
- System-wide orthogonal spectrum pool ($B_T = 225\;\mathrm{MHz}$) and deterministic per-node FCFS queueing;
- Complete sequential per-slot timing budget ($T_{\mathrm{dec}}^{(t)} + T_{\mathrm{ctrl}} + T_{\max}^{(t)} \le \Delta t = 5\;\mathrm{s}$, with $T_{\mathrm{ctrl}} = 0.10\;\mathrm{s}$).

## Repository Structure

```text
.
├── Compare_nsga_slot/        # Main S1–S8 benchmark (M4.m), HMD-NSGA-II, baselines, physics & plotting
├── S_3test/                  # Six-arm component ablation on Scenario S5 (Ablation_main.m)
├── baron_micro_v2/           # BARON 2x2 & 3x3 global certification, R1-3 energy & S8 replay scripts
└── Supplement/               # Supplementary_Material.pdf and R1-3 parameter/sensitivity CSV tables
```

## Software Requirements

- **MATLAB R2024b** (tested on Windows 10/11).
- **BARON** (optional; required only to re-run deterministic global certification in `baron_micro_v2/run_v2_formal.m` and `run_v3_formal.m`; certified `.mat` archives `v2_exact.mat` and `v3_exact.mat` are included).

## Reproducing the Main Experiments

### 1. Formal S1–S8 Multi-Algorithm Benchmark (Section V-E, Table IX, Figs. 6–10)

```matlab
cd('Compare_nsga_slot');
M4
```

- Runs all six algorithms (`HMD_NSGA_II`, warm-start `DNSGA_II`, `MOEAD`, `INSGA_II`, `NSGA_III`, `REMODDPG_Baseline`) across Scenarios S1–S8 (`30` independent runs $\times$ `10` slots, `75` runtime generations, per-slot InF-DH channel refreshes).
- Supporting post-processing and plotting scripts: `Summarize_S1_S8_Metrics.m`, `plotS3.m`, `Plot_Boxplots_S6.m`, `zhexian.m`.

### 2. Six-Arm Component Ablation on Scenario S5 (Section V-C, Table VII, Fig. 5)

```matlab
cd('S_3test');
Ablation_main
```

- Evaluates `HMD-Full`, `w/o ISMM`, `w/o LAMS`, `w/o Hybrid`, `w/o Diff.`, and cold-start `NSGA-II` over `30` paired runs $\times$ `10` slots under per-slot channel refreshes.
- Paired statistical analysis and trend plotting: `analyze_ablation_paired.m`, `Plot_Ablation_Trend.m`.

### 3. BARON-Certified Micro-Instance Validation (Section V-D, Table VIII, Supplement S-I–S-II)

```matlab
cd('baron_micro_v2');
run_v2_formal      % 2x2 BARON anchor certification (4 solves)
run_v2_hmd_gap     % 2x2 HMD-NSGA-II 30-run gap evaluation
run_v3_formal      % 3x3 BARON weighted-sum certification (11x6 = 66 solves)
run_v3_hmd_gap     % 3x3 HMD-NSGA-II 30-run gap evaluation
run_v3_multi_gap   % 3x3 10-run multi-algorithm comparison (HMD-NSGA-II, NSGA-II, MODDPG)
```

### 4. Energy Model Characterization and S8 Timing/Envelope Analysis (Sections V-B & V-E)

```matlab
cd('baron_micro_v2');
r1_3_main_figure          % Main manuscript Fig. 4 (MTDs 1, 5, 6)
r1_3_supplement_8MTD      % Supplement Figs. S-1 & S-2 (all 8 MTDs)
r1_3_tables               % Table VI & Supplement Tables S-VI–S-IX
plot_timing_and_s8_bars   % Main manuscript Figs. 6 & 7
```

## Notes

- Large raw Monte Carlo `.mat` archives (several GB) are excluded from git tracking via `.gitignore`; all summary tables, certified micro-instance `.mat` files, and `Supplement/Supplementary_Material.pdf` are included directly.
- All conclusions regarding the learning baseline (`REMODDPG_Baseline.m`) are specific to the evaluated preference-conditioned implementation documented in `Supplement/Supplementary_Material.pdf` (Section S-IV).
