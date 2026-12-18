# How Does Pulse Width Change Laser Heating in a TEM?

**Microscopy Hackathon 3 — Category 2: Physics Discovery (Challenge 2.9, Waviks Vesta)**  
**Author:** Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India  
**Challenge Proposer:** Ben Wolf (Waviks, Inc.)  
**Primary Experimental Study:** C. Liu *et al.*, *ACS Nano* **15**, 8638–8652 (2021), [doi:10.1021/acsnano.1c00571](https://doi.org/10.1021/acsnano.1c00571)

---

## Executive Summary & Answer to Challenge 2.9

**At unchanged nominal laser power ($9.2\,\mathrm{mW}$), reducing pulse duration from $10\,\mathrm{ms}$ to $300\,\mu\mathrm{s}$ reduces incident energy $33.3$-fold, while our nominal model predicts only a $17.5\%$ reduction in centre temperature rise above ambient ($R_{\mathrm{center}} = 0.825$) and a $23.3\%$ reduction in hole-averaged temperature rise above ambient ($R_{\mathrm{mean}} = 0.767$).**

First-principles multi-scale transport modeling, exact 2D elliptical Gaussian optics, and quantitative HRTEM analysis of Movies S1 and S2 explain why:

1. **Two-Scale Thermal Separation:** The $785\,\mathrm{nm}$ elliptical laser spot ($w_x = 3.7\,\mu\mathrm{m},\; w_y = 5.2\,\mu\mathrm{m}$ verified $1/e^2$ irradiance radii on the $40^\circ$-tilted grid; Wu *et al.* 2018) deposits only **$14.93\%$** of its power inside the central $2.5\,\mu\mathrm{m}$ suspended hole and **$74.57\%$** onto the surrounding coated $200\,\mathrm{nm}$ holey $\mathrm{SiN_x}$ web ($10.51\%$ in neighboring holes).
   - Inside the suspended hole, lateral equilibration is **ultrafast**: $\tau_{\mathrm{hole}} = 1.9\,\mathrm{ns}$ on $\mathrm{a\text{-}WSe}_x/\text{graphene}$ and **$43.1\,\mathrm{ns}$** on $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$ — fully saturated thousands of times over by $300\,\mu\mathrm{s}$.
   - Across the $0.5\times 0.5\,\mathrm{mm}$ porous $\mathrm{SiN_x}$ window ($R_{\mathrm{sink}} = 250\,\mu\mathrm{m}$, Maxwell/Rayleigh porosity factor $\eta_{\mathrm{por}} = 0.6098$), radial diffusion operates on a **millisecond timescale** ($\tau_{\mathrm{window}} = 3.40\,\mathrm{ms}$, $L_{\mathrm{diff}}(300\,\mu\mathrm{s}) = 61.7\,\mu\mathrm{m} < R_{\mathrm{sink}} < L_{\mathrm{diff}}(10\,\mathrm{ms}) = 356\,\mu\mathrm{m}$).
2. **Modest Peak $\Delta T$ Reduction vs. Three Distinct Integrated Quantities:** Shortening the pulse $33.3$-fold ($10\,\mathrm{ms} \to 300\,\mu\mathrm{s}$) at unchanged $9.2\,\mathrm{mW}$ reduces the predicted $\mathrm{MoSe_2}$ **temperature rise $\Delta T$ above $298\,\mathrm{K}$ ambient** by only **$17.5\%$ at hole centre ($R_{\mathrm{center}} = 0.825$, physical envelope $[0.689,\, 0.963]$)** and **$23.3\%$ hole-averaged ($R_{\mathrm{mean}} = 0.767$, envelope $[0.643,\, 0.941]$)** — ratios **strictly invariant** to the effective calibration scale factor $\eta_{\mathrm{deliv}}$. By contrast, three physically distinct integrated metrics (which are *not* interchangeable) change much more strongly:
   - **(a) Total integrated thermal response including cooling** $\int_0^\infty \Delta T(t)\,dt$: **$33.3$-fold reduction** (exact ratio $t_1/t_2 = 0.030$ in any linear passive model);
   - **(b) Pulse-on thermal impulse** $\int_0^{t_p} \Delta T(t)\,dt$: **$45.1$-fold reduction** (`0.0222` ratio for hole mean);
   - **(c) Illustrative Arrhenius kinetic dose** $\int_0^\infty \exp(-E_a / k_B T(t))\,dt$: **$\sim 256$-fold reduction** for an illustrative activation energy $E_a = 1.0\,\mathrm{eV}$ under the nominal calibrated trajectory (strongly dependent on both the assumed $E_a$ and the absolute temperature scale).
3. **Model Predictions, Calibration Transparency & Range Overlap:** Unpaired absolute temperature predictions overlap between Case 2 ($[382,\, 712]\,\mathrm{K}$ calibrated hole-mean envelope) and Case 3 ($[369,\, 633]\,\mathrm{K}$) because multiplicative optical and transport uncertainties ($\eta_{\mathrm{deliv}}, \alpha, \kappa_{\mathrm{SiNx}}$) dominate absolute scale. On any single specimen under a paired pulse-width switch, those scale factors cancel algebraically, reducing predicted **temperature rise $\Delta T$ above $298\,\mathrm{K}$ ambient** by $6\text{--}36\%$ ($R_{\mathrm{mean}} \in [0.643,\, 0.941]$). All absolute temperatures and spatial gradients are **model predictions with parameter sensitivity**, not experimentally validated transient temperatures.
4. **Stretch Goal (Predicted Center-to-Edge Gradient at $300\,\mu\mathrm{s}$):** Because $\tau_{\mathrm{hole}} \ll 300\,\mu\mathrm{s}$, the predicted intra-hole center-to-rim temperature difference on $\mathrm{MoSe_2}$ is **$158.1\,\mathrm{K}$** (1D radial PDE; **$159.1\,\mathrm{K}$** in 2D homogenized elliptical PDE with **$2.11\,\mathrm{K}$** major-vs-minor rim anisotropy; **$157.1\,\mathrm{K}$** in 2D explicit periodic hole-array PDE) — virtually identical to $10\,\mathrm{ms}$ and $29\times$ steeper than the predicted gradient on graphene (**$5.5\,\mathrm{K}$**).
5. **Experimental Movie Observations vs. Proposed Mechanisms (`S1` Graphene & `S2` $\mathrm{MoSe_2}$ at $9.2\,\mathrm{mW}$, frames 76–80 after 75 staircase pulses at $0.5\,\mathrm{Hz}$ with negligible inter-pulse thermal pile-up):**
   - *Measured observations:* In **Movie S1 (graphene, $0.02959\,\mathrm{nm/px}$)** at $9.2\,\mathrm{mW}$, real-space line profiles measure $d_{002} = 0.668 \pm 0.022\,\mathrm{nm}$ ($0.732\,\mathrm{nm}$ local FFT) with vertical $(002)$ ribbon area fraction reaching $7.95\%$ ($11.44\%$ at $10.0\,\mathrm{mW}$, collapsing to $\le 0.58\%$ by $13.4\text{--}14.9\,\mathrm{mW}$). In **Movie S2 ($\mathrm{MoSe_2}$, $0.05908\,\mathrm{nm/px}$)** at $9.2\,\mathrm{mW}$, vertical $(002)$ ribbon area fraction is $0.58\%$ ($13.7\times$ lower than on graphene), while off-axis polycrystalline $\{100\}$ FFT power rises $+40\%$ above the $0\,\mathrm{mW}$ baseline ahead of an $8.5\times$ surge in $\mathrm{MoSe_2}$-aligned $\{100\}$ Bragg power at $13.4\text{--}14.9\,\mathrm{mW}$.
   - *Interpretation & limits:* These structural observations are **not** experimental validation of predicted transient temperatures, and the substrate-dependent morphology is **not explained uniquely by temperature**: although our model predicts higher temperatures on $\mathrm{MoSe_2}$ than on graphene at $9.2\,\mathrm{mW}$, substrate chemistry and van der Waals epitaxial binding/rotation barriers also differ substantially between graphene and $\mathrm{MoSe_2}$.
6. **Principal Recommendation & Decision-Changing Measurement:**
   - *Principal experimental test:* Run the direct **$300\,\mu\mathrm{s}$ vs. $10\,\mathrm{ms}$ pulse-width comparison at unchanged nominal power ($9.2\,\mathrm{mW}$)** on virgin $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$ apertures while logging radial ROI coordinates ($r/r_{\mathrm{hole}}$) to control for the predicted intra-hole gradient. (By contrast, holding pulse energy constant $P = E_p/t_p$ drives peak power and predicted peak $\Delta T$ upward as $1/t_p$ for $t_p \gg \tau_{\mathrm{hole}}$.)
   - *Useful follow-up:* Pair this with a **matched cumulative on-time comparison** ($167\times 300\,\mu\mathrm{s}$ pulses vs. $5\times 10\,\mathrm{ms}$ pulses at $9.2\,\mathrm{mW}$, $50\,\mathrm{ms}$ total on-time), explicitly accounting for the **differing number of thermal cycles ($167$ vs. $5$)** when interpreting solid-state nucleation and cycling effects.
   - *One measurement capable of changing the recommendation:* Measure circumferentially integrated hole-center SAED $\{100\}$ crystallinity (and core-loss EELS $\mathrm{Se/W}$, or gated low-loss EELS exciton-A redshift $\Delta E_A(300\,\mu\mathrm{s})/\Delta E_A(10\,\mathrm{ms})$) under $167\times 300\,\mu\mathrm{s}$ vs. $5\times 10\,\mathrm{ms}$ at $9.2\,\mathrm{mW}$. If $167\times 300\,\mu\mathrm{s}$ shows **no detectable crystalline $\{100\}$ emergence ($\Delta I_{\{100\}}/I_{\mathrm{bg}} < 0.05$)** or gated EELS measures **$\Delta E_A(300\,\mu\mathrm{s})/\Delta E_A(10\,\mathrm{ms}) < 0.50$** (implying effective relaxation time $\tau_{\mathrm{eff}} > 433\,\mu\mathrm{s}$), then unchanged-$9.2\,\mathrm{mW}$ short-pulse operation is insufficient to drive crystallization and the protocol recommendation changes.

---

## Key Numerical Results (Verified 8/8 Independently)

| Case / Check | Conditions ($T_0$, $P_{\mathrm{nom}}$, $t_p$) | Hole Mean $T(t_p)$ Nom. [CW-Cal. Env.] | Hole Center $T(t_p)$ Nom. [CW-Cal. Env.] | Center-to-Rim $\Delta T$ | Unfitted ($\eta=1$) Mean | Cooling $t_{50\%}$ (Center / Rim) |
|---|---|---:|---:|---:|---:|---:|
| **`zero_power`** | $298.0\,\mathrm{K}$, $0.0\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$298.00\,\mathrm{K}$** (dev $0.0\,\mathrm{K}$) | **$298.00\,\mathrm{K}$** | $0.0\,\mathrm{K}$ | $298.00\,\mathrm{K}$ | — |
| **`ref_cw_mose2_77K`** | Bare 1L $\mathrm{MoSe_2}$, $77\,\mathrm{K}$ CW (`Fig. S10`) | **$16.89\,\mathrm{K/mW}$** (target $17.0$; OLS $17.88$) | **$19.80\,\mathrm{K/mW}$** | $2.91\,\mathrm{K/mW}$ | $64.37\,\mathrm{K/mW}$ | CW (fitted $\eta_{\mathrm{deliv}}=0.2623^\dagger$) |
| **`case1_graphene_10ms`** | $\mathrm{WSe}_x$/1L Gr, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$398.1\,\mathrm{K}$** $[329.7,\, 468.9]$ | **$400.8\,\mathrm{K}$** $[330.4,\, 471.7]$ | **$5.5\,\mathrm{K}$** | $679.7\,\mathrm{K}$ | $51.8\,\mu\mathrm{s}$ / $74.1\,\mu\mathrm{s}$ |
| **`case2_mose2_10ms`** | $\mathrm{WSe}_x$/1L $\mathrm{MoSe_2}$, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$541.8\,\mathrm{K}$** $[382.3,\, 711.9]$ | **$622.0\,\mathrm{K}$** $[411.3,\, 876.9]$ | **$158.1\,\mathrm{K}$** | $1227.6\,\mathrm{K}$ | $0.148\,\mu\mathrm{s}$ / $84.1\,\mu\mathrm{s}$ |
| **`case3_mose2_300us`** | $\mathrm{WSe}_x$/1L $\mathrm{MoSe_2}$, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $300\,\mu\mathrm{s}$ | **$485.0\,\mathrm{K}$** $[368.6,\, 632.9]$ | **$565.1\,\mathrm{K}$** $[397.6,\, 819.7]$ | **$158.1\,\mathrm{K}$** ($159.1\,\mathrm{K}$ 2D) | $1011.0\,\mathrm{K}$ | $0.077\,\mu\mathrm{s}$ / $15.9\,\mu\mathrm{s}$ |

> $^\dagger$ **Explicit Effective Calibration Factor & Anti-Circularity Audit:** The $77\,\mathrm{K}$ bare suspended $\mathrm{MoSe_2}$ CW experiment is physically distinct from the $298\,\mathrm{K}$ precursor-coated pulsed specimens. Here `eta_deliv_cw_fitted = 0.2623` (exact PDE `0.2641`, CW-consistent envelope `[0.0886, 0.6909]`) is an **effective fitted calibration factor** anchored to the $77\,\mathrm{K}$ CW slope (`~17 K/mW`) that may absorb multiple model uncertainties (specimen-plane power delivery, alignment, effective absorptance, and effective membrane/interface conductance) rather than representing a uniquely measured optical transmission efficiency. Accordingly, **both CW-calibrated (`0.2623`) and uncalibrated (`1.0`) model predictions** are presented side by side throughout. The primary pulse-width ratios ($R_{\mathrm{mean}} = 0.767$, $R_{\mathrm{center}} = 0.825$) cancel this scale factor identically. Global PDE energy conservation holds to $< 1.3\times 10^{-9}$ (1D) and $< 7.5\times 10^{-8}$ (2D); radiative loss is $1.0\text{--}1.5\%$ ($-0.02\text{ to }-0.43\,\mathrm{K}$).

---

## Repository Map

```text
Laser/
├── README.md                          # Project overview, key tables, reproduction & usage guide
├── run_simulation.py                  # One-command full reproduction (--all) & interactive CLI
├── pyproject.toml & requirements.txt  # Python >=3.8 package metadata and dependencies
├── theory/                            # First-principles physics derivations & SI parameter schema
│   ├── analytical_model_15min.md      # Single-mode, multi-mode convex hull, self-adjointness, CW non-uniqueness
│   ├── absorbed_power_and_geometry.md # Exact 2D Gaussian hole overlap & 40 deg coherent Abeles TMM optics
│   ├── material_properties_and_transport.md # 2D/SiNx transport, timescales, CW audit, experiment design
│   └── parameters_table.{json,csv}    # 43 SI parameters tagged measured / literature_estimate / fitted / assumed
├── src/
│   ├── laser_tem/                     # Reusable thermal-optical simulation package
│   │   ├── optics.py                  # Elliptical Gaussian, polar quadrature, holey-grid partition, Abeles TMM
│   │   ├── lumped.py                  # Analytical 1-mode heating/cooling, R(tau) thresholds, thermal dose, pulse train
│   │   ├── multimode.py               # Coupled 2-node eigensolver, N-mode relaxation, CW non-uniqueness generator
│   │   ├── spatial_pde.py             # Conservative 1D radial (spectral/BDF) & 2D Cartesian (TR-BDF2) 2-field PDEs
│   │   ├── sensitivity.py             # Category-tagged OAT tornado, LHS envelopes, experiment-design curves
│   │   ├── plotting.py & pipeline.py  # Publication styling & master Stage 2 reproducible runner
│   └── experiment/                    # Independent movie analysis & from-scratch verification
│       ├── video_decoder.py           # Pure-stdlib/Python MP4 frame reader
│       ├── analyze_movies.py          # Calibrated HRTEM FFT, fringe, orientation & registration analysis (S1 & S2)
│       └── independent_checks.py      # Zero-shared-import independent verification (8/8 PASS)
├── notebooks/
│   └── Challenge_2_9_Laser_Heating_TEM.ipynb  # Executed interactive Jupyter notebook (Run All ready)
├── results/                           # Machine-readable simulation tables & verification audits
│   ├── case{1,2,3}_*.csv              # Full heating + cooling trajectories (nominal + CW bounds + unfitted)
│   ├── summary_temperatures.json      # Complete temperature, ratio, cooling, dose & 2D stretch-goal summary
│   ├── cw_77k_comparison.{json,csv}   # Point-by-point 77 K bare MoSe2 CW EELS audit
│   ├── regime_map_data.csv & nonuniqueness_models.csv
│   ├── sensitivity_sweep.csv & experiment_design_sweep.csv
│   ├── validation_report.json         # Mesh/time convergence, energy balance & 1D-vs-2D checks
│   └── independent_verification.{json,md}  # Independent from-scratch verification report (8/8 PASS)
├── figures/
│   ├── model/                         # 4 publication figures (vector PDF + 300 dpi PNG)
│   └── experiment/                    # 2 calibrated annotated Movie S1 & S2 figures (PDF + 300 dpi PNG)
├── deliverables/                      # Compiled submission PDFs, LaTeX sources & walkthroughs
│   ├── project_summary.pdf            # Strictly 2-page publication-grade project summary PDF
│   ├── project_summary.tex            # Editable LaTeX source for the 2-page project summary
│   ├── presentation_slides.pdf        # 4-slide 16:9 widescreen presentation deck PDF
│   ├── presentation_slides.tex        # Editable LaTeX Beamer source for the 4-slide deck
│   ├── video_narration_105s.md        # Timed 105 s (~246-word) spoken narration script
│   └── calculation_explanation_for_ayush.md # Complete PhD-level derivation & calculation walkthrough
├── tests/
│   └── test_laser_tem.py              # Automated verification suite (unittest & pytest compatible)
└── data/
    ├── raw/starter/                   # Official Challenge 2.9 starter CSVs & start-here.html
    └── processed/                     # Verified experimental metadata & quantitative movie metrics (JSON/CSV)
```

---

## Submission Deliverables

All publication-ready hackathon deliverables are compiled and verified inside `deliverables/`:

- **2-Page Project Summary:** [`deliverables/project_summary.pdf`](deliverables/project_summary.pdf) (source: [`deliverables/project_summary.tex`](deliverables/project_summary.tex)) — strictly 2 US-Letter pages embedding all 6 vector PDF model & experimental figures, verified PDE summary tables, explicit CW 77 K fit audit, and follow-up experiment / overturning criterion.
- **Presentation Slides (16:9 Widescreen, 4 Slides):** [`deliverables/presentation_slides.pdf`](deliverables/presentation_slides.pdf) (source: [`deliverables/presentation_slides.tex`](deliverables/presentation_slides.tex)) — visually verified 4-slide deck ready for the ~2-minute video recording.
- **Timed Spoken Narration Script:** [`deliverables/video_narration_105s.md`](deliverables/video_narration_105s.md) — concise ~200-word spoken narration timed slide-by-slide across the 4-slide deck.
- **Author Derivation Walkthrough:** [`deliverables/calculation_explanation_for_ayush.md`](deliverables/calculation_explanation_for_ayush.md) — self-contained PhD-level derivation and numerical reference aligned with every equation and table in `theory/` and `results/`.

---

## Dependencies & Quick Start

### Dependencies
- **Python** $\ge 3.8$ (`numpy >= 1.22`, `scipy >= 1.9`, `matplotlib >= 3.5`, `pandas >= 1.4`)
- Optional for notebook execution: `jupyter`, `nbconvert`, `nbformat`, `ipykernel`
```bash
pip install -r requirements.txt
# Optional editable package install (also registers the `laser-tem-pipeline` CLI):
pip install -e . --no-build-isolation
```

### 1. One-Command Full Reproduction (All Tables & Model Figures, ~28 s)
```bash
python3 run_simulation.py --all
```
(Equivalently: `PYTHONPATH=src python3 -m laser_tem.pipeline`.)

### 2. Custom Interactive CLI (Change Power, Pulse Width, Substrate & Thermal Properties)
```bash
# Default Case 3 (MoSe2, 9.2 mW, 300 us, CW-calibrated eta_deliv=0.2623):
python3 run_simulation.py --substrate MoSe2 --power-mw 9.2 --pulse-us 300

# Case 1 (Graphene, 9.2 mW, 10 ms) saving time series CSV and diagnostic plot:
python3 run_simulation.py --substrate graphene --power-mw 9.2 --pulse-ms 10 \
    --out-csv /tmp/graphene_10ms.csv --out-plot /tmp/graphene_10ms.png

# Unfitted eta_deliv=1.0 reference at 15 mW, 100 us with radiative heat loss enabled:
python3 run_simulation.py --substrate MoSe2 --power-mw 15.0 --pulse-us 100 \
    --eta-deliv 1.0 --include-radiation --json

# Zero-power sanity check (must hold at 298.00 K identically):
python3 run_simulation.py --substrate MoSe2 --power-mw 0.0 --pulse-ms 10
```

### 3. Interactive Jupyter Notebook (`Run All`)
Open `notebooks/Challenge_2_9_Laser_Heating_TEM.ipynb`, adjust `CUSTOM_SUBSTRATE`, `CUSTOM_POWER_MW`, `CUSTOM_PULSE_WIDTH_US`, `ETA_DELIV`, or thermal conductivities in Cell 2, and click **Run All** (or execute headlessly):
```bash
jupyter nbconvert --to notebook --execute --inplace notebooks/Challenge_2_9_Laser_Heating_TEM.ipynb
```

### 4. Automated Verification Suites
```bash
# Core solver & CLI unit tests (works with both stdlib unittest and pytest):
python3 -m unittest discover -s tests -v

# Independent from-scratch verification (zero shared laser_tem solver imports, 8/8 checks):
python3 src/experiment/independent_checks.py
```

---

## External Movie & Supporting Literature Download Instructions

Large binary files (`*.mp4`, `*.pdf`) are excluded from Git via `.gitignore`, while all verified starter CSVs and extracted quantitative movie metrics (`data/processed/movie_staircase_metrics.csv`, `data/processed/movie_analysis_metrics.json`) are included directly in this repository. To re-run raw movie frame extraction (`python3 src/experiment/analyze_movies.py`), download the primary open-access sources into `data/raw/`:

- **Movie S1 (`a-WSex / Graphene`, 231 frames):** `https://ndownloader.figshare.com/files/27830016` $\to$ `data/raw/nn1c00571_si_002_graphene_S1.mp4` ([doi:10.1021/acsnano.1c00571.s002](https://doi.org/10.1021/acsnano.1c00571.s002))
- **Movie S2 (`a-WSex / MoSe2`, 178 frames):** `https://ndownloader.figshare.com/files/27830019` $\to$ `data/raw/nn1c00571_si_003_mose2_S2.mp4` ([doi:10.1021/acsnano.1c00571.s003](https://doi.org/10.1021/acsnano.1c00571.s003))
- **Supporting Information PDF (`Note S1`, Figs. S1–S12):** [doi:10.1021/acsnano.1c00571.s001](https://doi.org/10.1021/acsnano.1c00571.s001) (ACS Figshare collection `5409492`)
- **Open Companion Dissertation (UTK TRACE):** `https://trace.tennessee.edu/server/api/core/bitstreams/e766c9eb-a0e3-4f67-b7de-2b4e2ac0d5e8/content`
- **Beam-Radius Reference (Wu *et al.*, *Microsc. Microanal.* 24, 647–656, 2018):** `https://par.nsf.gov/servlets/purl/10084719#page=4`
