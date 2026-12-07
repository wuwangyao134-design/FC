# Collaborative Resource Management for Green Industrial IoT: Multi-Objective Modeling and Optimization

Official MATLAB implementation and reproducibility package for **HMD-NSGA-II** accompanying our revised *IEEE Internet of Things Journal* manuscript (**IoT-67221-2026.R2**):

> **Zuoxun Wang, Wangyao Wu, and Guijuan Wang**, *"Collaborative Resource Management for Green Industrial IoT: Multi-Objective Modeling and Optimization."*

> **Note:** The authoritative **Revision 2 (`IoT-67221-2026.R2`)** source code, certified BARON micro-instance records, and supplementary material are located in **[`FC_GitHub_Release/`](FC_GitHub_Release/)**. The older `R2_Reproducibility/` folder is retained only as a historical archive from the previous revision round.

---

## Key Modeling & Experimental Protocol (Revision 2)

- **Energy models**: Measured 5G RedCap uplink radio power (`Quectel RG255C`, n78 band) and CMOS dynamic fog computation energy ($\kappa = 10^{-28}\;\mathrm{J}\cdot\mathrm{s}^2/\mathrm{cycle}^3$, $C_{\mathrm{pu}} = 1000\;\mathrm{cycles/bit}$).
- **Wireless channel**: Sampled two-state 3GPP TR 38.901 InF-DH propagation with per-slot channel refreshes shared identically across all compared methods.
- **Spectrum & queueing**: Single system-wide orthogonal bandwidth pool ($B_T = 225\;\mathrm{MHz}$) and deterministic per-node FCFS execution.
- **Complete per-slot timing budget**: $T_{\mathrm{dec}}^{(t)} + T_{\mathrm{ctrl}} + T_{\max}^{(t)} \le \Delta t = 5\;\mathrm{s}$ ($T_{\mathrm{ctrl}} = 0.10\;\mathrm{s}$), separating feasible-front rate (FFR) from complete-budget deadline satisfaction rate (DSR).
- **Optimization budget**: Offline fog-node deployment ($200$ generations, fixed at runtime) and online per-slot scheduling ($N = 100$, $G_{\max} = 75$ generations, $30$ independent runs $\times$ $10$ slots).

---

## Repository Structure

```text
FC_GitHub_Release/
├── Compare_nsga_slot/        # Main S1–S8 benchmark (M4.m), HMD-NSGA-II, baselines, physics & plotting
├── S_3test/                  # Six-arm component ablation on Scenario S5 (Ablation_main.m)
├── baron_micro_v2/           # BARON 2x2 & 3x3 global certification, R1-3 energy & S8 replay scripts
├── Supplement/               # Supplementary_Material.pdf (Sections S-I–S-VIII) & R1-3 CSV tables
└── README.md                 # Detailed package documentation
```

---

## Requirements

Tested in **MATLAB R2024b** on Windows:
- **Statistics and Machine Learning Toolbox** (evolutionary experiments and Wilcoxon tests);
- **Deep Learning Toolbox** (adapted preference-conditioned MODDPG baseline);
- **BARON** (optional; required only to re-run deterministic global certification in `run_v2_formal.m` / `run_v3_formal.m`; certified `.mat` archives `v2_exact.mat` and `v3_exact.mat` are included).

---

## Primary Entry Points

### 1. Formal S1–S8 Multi-Algorithm Benchmark (Section V-E, Table IX, Figs. 6–10)
```matlab
cd('FC_GitHub_Release/Compare_nsga_slot');
M4
```
Evaluates `HMD_NSGA_II`, warm-start `DNSGA_II` (NSGA-II), `MOEAD`, `INSGA_II`, `NSGA_III`, and `REMODDPG_Baseline` (MODDPG) across S1–S8 (`30` runs $\times$ `10` slots, `75` runtime generations, per-slot InF-DH refreshes). Supporting analysis and plotting scripts: `Summarize_S1_S8_Metrics.m`, `plotS3.m`, `Plot_Boxplots_S6.m`, `zhexian.m`.

### 2. Six-Arm Component Ablation on Scenario S5 (Section V-C, Table VII, Fig. 5)
```matlab
cd('FC_GitHub_Release/S_3test');
Ablation_main
```
Compares `HMD-Full`, `w/o ISMM`, `w/o LAMS`, `w/o Hybrid`, `w/o Diff.`, and cold-start `NSGA-II` over `30` paired runs $\times$ `10` slots. Paired Wilcoxon analysis and trend plotting: `analyze_ablation_paired.m`, `Plot_Ablation_Trend.m`.

### 3. BARON-Certified $2\times 2$ and $3\times 3$ Micro-Instances (Section V-D, Table VIII, Supplement S-I–S-II)
```matlab
cd('FC_GitHub_Release/baron_micro_v2');
run_v2_formal      % 2x2 BARON anchor certification (4 solves)
run_v2_hmd_gap     % 2x2 HMD-NSGA-II 30-run gap evaluation
run_v3_formal      % 3x3 BARON weighted-sum certification (11x6 = 66 solves)
run_v3_hmd_gap     % 3x3 HMD-NSGA-II 30-run gap evaluation
run_v3_multi_gap   % 3x3 10-run three-way comparison (HMD-NSGA-II, NSGA-II, MODDPG)
```

### 4. Energy Model Characterization & S8 Timing/Envelope Figures (Sections V-B & V-E)
```matlab
cd('FC_GitHub_Release/baron_micro_v2');
r1_3_main_figure          % Manuscript Fig. 4 (MTDs 1, 5, 6)
r1_3_supplement_8MTD      % Supplement Figs. S-1 & S-2 (all 8 MTDs)
r1_3_tables               % Manuscript Table VI & Supplement Tables S-VI–S-IX
plot_timing_and_s8_bars   % Manuscript Figs. 6 & 7
```

---

## Naming & Reproducibility Notes

- In saved result structures: `MyNSGA_II` = HMD-NSGA-II, `NSGA_II` = warm-start NSGA-II (`DNSGA_II.m`), `MOEA_D` = MOEA/D, `DRL_Baseline` = adapted MODDPG (`REMODDPG_Baseline.m`).
- Complete micro-instance settings, normalization constants, energy sensitivity tables, MODDPG training details, S2/S4 Pareto frontiers, and 30-run cross-scale discrete-crossover probe statistics are documented in [`FC_GitHub_Release/Supplement/Supplementary_Material.pdf`](FC_GitHub_Release/Supplement/Supplementary_Material.pdf) (Sections S-I–S-VIII).
