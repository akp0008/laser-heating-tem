# How Does Pulse Width Change Laser Heating in a TEM?

**Microscopy Hackathon 3 — Category 2: Physics Discovery (Challenge 2.9, Waviks Vesta)**  
**Author:** Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India  
**Challenge Proposer:** Ben Wolf (Waviks, Inc.)  
**Primary Experimental Study:** C. Liu *et al.*, *ACS Nano* **15**, 8638–8652 (2021), [doi:10.1021/acsnano.1c00571](https://doi.org/10.1021/acsnano.1c00571)

---

## Executive Summary & Answer to Challenge 2.9

A common intuition is that shortening a TEM laser pulse by **$33.3\times$** (from $10\,\mathrm{ms}$ to $300\,\mu\mathrm{s}$ at fixed $9.2\,\mathrm{mW}$ nominal power) should dramatically cool the specimen. First-principles multi-scale transport modeling, exact 2D elliptical Gaussian optics, and quantitative HRTEM analysis of Movies S1 and S2 prove a much richer physical reality:

1. **Two-Scale Thermal Separation:** The $785\,\mathrm{nm}$ elliptical laser spot ($w_x = 3.7\,\mu\mathrm{m},\; w_y = 5.2\,\mu\mathrm{m}$ verified $1/e^2$ irradiance radii on the $40^\circ$-tilted grid; Wu *et al.* 2018) deposits only **$14.93\%$** of its power inside the central $2.5\,\mu\mathrm{m}$ suspended hole and **$74.57\%$** onto the surrounding coated $200\,\mathrm{nm}$ holey $\mathrm{SiN_x}$ web ($10.51\%$ in neighboring holes).
   - Inside the suspended hole, lateral equilibration is **ultrafast**: $\tau_{\mathrm{hole}} = 1.9\,\mathrm{ns}$ on $\mathrm{a\text{-}WSe}_x/\text{graphene}$ and **$43.1\,\mathrm{ns}$** on $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$ — fully saturated thousands of times over by $300\,\mu\mathrm{s}$.
   - Across the $0.5\times 0.5\,\mathrm{mm}$ porous $\mathrm{SiN_x}$ window ($R_{\mathrm{sink}} = 250\,\mu\mathrm{m}$, Maxwell/Rayleigh porosity factor $\eta_{\mathrm{por}} = 0.6098$), radial diffusion operates on a **millisecond timescale** ($\tau_{\mathrm{window}} = 3.40\,\mathrm{ms}$, $L_{\mathrm{diff}}(300\,\mu\mathrm{s}) = 61.7\,\mu\mathrm{m} < R_{\mathrm{sink}} < L_{\mathrm{diff}}(10\,\mathrm{ms}) = 356\,\mu\mathrm{m}$).
2. **Modest Peak Cooling vs. Massive Kinetic Dwell-Time Compression:** Shortening the pulse $33.3\times$ ($10\,\mathrm{ms} \to 300\,\mu\mathrm{s}$) at fixed $9.2\,\mathrm{mW}$ reduces the $\mathrm{MoSe_2}$ peak temperature rise $\Delta T$ by only **$17.5\%$ at hole center ($R_{\mathrm{center}} = 0.825$, bounds $[0.689,\, 0.963]$)** and **$23.3\%$ hole-averaged ($R_{\mathrm{mean}} = 0.767$, bounds $[0.643,\, 0.941]$)** — a ratio **strictly invariant** to the unmeasured optical delivery factor $\eta_{\mathrm{deliv}}$. Simultaneously, pulse-on thermal impulse $\int_0^{t_p}\Delta T\,dt$ drops **$45\times$** and thermally activated Arrhenius crystallization/desorption dose ($E_a = 1.0\,\mathrm{eV}$) drops **$\sim 256\times$**.
3. **Why Unpaired Ranges Overlap While Paired Pulse Switching Does Not:** Unpaired absolute temperature bounds overlap between Case 2 ($[382,\, 712]\,\mathrm{K}$ CW-consistent mean) and Case 3 ($[369,\, 633]\,\mathrm{K}$) due to multiplicative optical/conductivity scale uncertainty ($\eta_{\mathrm{deliv}}, \alpha, \kappa_{\mathrm{SiNx}}$). On any single specimen, those scale factors cancel algebraically, forcing Case 3 to be strictly cooler by $6\text{--}36\%$ in $\Delta T$.
4. **Stretch Goal (Center-to-Edge Gradient at $300\,\mu\mathrm{s}$):** Because $\tau_{\mathrm{hole}} \ll 300\,\mu\mathrm{s}$, the intra-hole center-to-rim drop on $\mathrm{MoSe_2}$ is **$158.1\,\mathrm{K}$** (1D radial PDE; **$159.1\,\mathrm{K}$** in 2D homogenized elliptical PDE with only **$2.11\,\mathrm{K}$** major-vs-minor rim anisotropy; **$157.1\,\mathrm{K}$** in 2D explicit periodic hole-array PDE) — identical to $10\,\mathrm{ms}$ and $29\times$ steeper than nearly isothermal graphene (**$5.5\,\mathrm{K}$**).
5. **Experimental Movie Verification (`S1` Graphene vs. `S2` $\mathrm{MoSe_2}$ at $9.2\,\mathrm{mW}$, frames 76–80 after 75 staircase pulses at $0.5\,\mathrm{Hz}$ with zero thermal pile-up):**
   - **Graphene (`S1`, $0.02959\,\mathrm{nm/px}$):** Cooler regime ($T_{\mathrm{mean}} \approx 398\,\mathrm{K}$ nominal, near MEMS E-chip Regime I onset $433\,\mathrm{K}$) traps vertically aligned Se-rich $(002)$ $\mathrm{WSe}_{2+x}$ ribbons ($d_{002} = 0.668 \pm 0.022\,\mathrm{nm}$ real-space; $0.732\,\mathrm{nm}$ local FFT; area fraction peaks at $7.95\%$ at $9.2\,\mathrm{mW}$ and $11.44\%$ at $10.0\,\mathrm{mW}$ before collapsing at $13.4\,\mathrm{mW}$).
   - **$\mathrm{MoSe_2}$ (`S2`, $0.05908\,\mathrm{nm/px}$):** Hotter regime ($T_{\mathrm{center}} \approx 622\,\mathrm{K}$, crossing Regime II $573\,\mathrm{K}$) combined with stronger vdW epitaxy suppresses vertical $(002)$ ribbons **$13.7\times$** ($0.58\%$ area fraction), nucleating planar poly-$\{100\}$ 2D $\mathrm{WSe_2}$ nanodomains ($+40\%$ off-axis $\{100\}$ power) ahead of an $8.5\times$ epitaxial Bragg surge at $13.4\text{--}14.9\,\mathrm{mW}$.
6. **Recommendation & Overturning Test:** Testing $300\,\mu\mathrm{s}$ at $9.2\,\mathrm{mW}$ on $\mathrm{MoSe_2}$ is **worth running specifically as a constant-power kinetic dwell-time decoupling test** (Arm A: fixed $9.2$ & $13.5\,\mathrm{mW}$ sweep from $100\,\mathrm{ns} \to 10\,\mathrm{ms}$ at matched $N\cdot t_p = 50\,\mathrm{ms}$, logging radial hole coordinates $r/r_{\mathrm{hole}}$; avoid Arm B constant-energy sweeps below $185\,\mu\mathrm{s}$ where peak power triggers $>1100\,\mathrm{K}$ ablation). **Falsifiable overturning measurement:** Compare $167\times 300\,\mu\mathrm{s}$ pulses ($50.1\,\mathrm{ms}$ on-time) against $5\times 10\,\mathrm{ms}$ pulses ($50.0\,\mathrm{ms}$) on virgin $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$ at $9.2\,\mathrm{mW}$ via hole-center SAED $\{100\}$ ring intensity and EELS $\mathrm{Se/W}$ (or gated exciton-A EELS). If $167\times 300\,\mu\mathrm{s}$ yields no crystalline $\{100\}$ emergence ($\Delta I_{\{100\}}/I_{\mathrm{bg}} < 0.05$) or $\Delta E_A(300\,\mu\mathrm{s})/\Delta E_A(10\,\mathrm{ms}) < 0.50$ ($\tau_{\mathrm{eff}} > 433\,\mu\mathrm{s}$), fixed-$9.2\,\mathrm{mW}$ short-pulse crystallization is overturned in favor of power-compensated ($14\text{--}18\,\mathrm{mW}$) exposures.

---

## Key Numerical Results (Verified 8/8 Independently)

| Case / Check | Conditions ($T_0$, $P_{\mathrm{nom}}$, $t_p$) | Hole Mean $T(t_p)$ Nom. [CW-Cal. Env.] | Hole Center $T(t_p)$ Nom. [CW-Cal. Env.] | Center-to-Rim $\Delta T$ | Unfitted ($\eta=1$) Mean | Cooling $t_{50\%}$ (Center / Rim) |
|---|---|---:|---:|---:|---:|---:|
| **`zero_power`** | $298.0\,\mathrm{K}$, $0.0\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$298.00\,\mathrm{K}$** (dev $0.0\,\mathrm{K}$) | **$298.00\,\mathrm{K}$** | $0.0\,\mathrm{K}$ | $298.00\,\mathrm{K}$ | — |
| **`ref_cw_mose2_77K`** | Bare 1L $\mathrm{MoSe_2}$, $77\,\mathrm{K}$ CW (`Fig. S10`) | **$16.89\,\mathrm{K/mW}$** (target $17.0$; OLS $17.88$) | **$19.80\,\mathrm{K/mW}$** | $2.91\,\mathrm{K/mW}$ | $64.37\,\mathrm{K/mW}$ | CW (fitted $\eta_{\mathrm{deliv}}=0.2623^\dagger$) |
| **`case1_graphene_10ms`** | $\mathrm{WSe}_x$/1L Gr, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$398.1\,\mathrm{K}$** $[329.7,\, 468.9]$ | **$400.8\,\mathrm{K}$** $[330.4,\, 471.7]$ | **$5.5\,\mathrm{K}$** | $679.7\,\mathrm{K}$ | $51.8\,\mu\mathrm{s}$ / $74.1\,\mu\mathrm{s}$ |
| **`case2_mose2_10ms`** | $\mathrm{WSe}_x$/1L $\mathrm{MoSe_2}$, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $10\,\mathrm{ms}$ | **$541.8\,\mathrm{K}$** $[382.3,\, 711.9]$ | **$622.0\,\mathrm{K}$** $[411.3,\, 876.9]$ | **$158.1\,\mathrm{K}$** | $1227.6\,\mathrm{K}$ | $0.148\,\mu\mathrm{s}$ / $84.1\,\mu\mathrm{s}$ |
| **`case3_mose2_300us`** | $\mathrm{WSe}_x$/1L $\mathrm{MoSe_2}$, $298\,\mathrm{K}$, $9.2\,\mathrm{mW}$, $300\,\mu\mathrm{s}$ | **$485.0\,\mathrm{K}$** $[368.6,\, 632.9]$ | **$565.1\,\mathrm{K}$** $[397.6,\, 819.7]$ | **$158.1\,\mathrm{K}$** ($159.1\,\mathrm{K}$ 2D) | $1011.0\,\mathrm{K}$ | $0.077\,\mu\mathrm{s}$ / $15.9\,\mu\mathrm{s}$ |

> $^\dagger$ **Explicit Fit & Anti-Circularity Audit:** Because `specimen_plane_pulse_power_mW` is blank in `published-exposure-metadata.csv`, `eta_deliv_cw_fitted = 0.2623` (exact PDE `0.2641`, CW-consistent range `[0.0886, 0.6909]`) is explicitly fitted solely to the independent 77 K bare-$\mathrm{MoSe_2}$ CW EELS slope (`~17 K/mW`). It serves as a calibration anchor—not circular validation. Both CW-calibrated and unfitted (`eta_deliv = 1.0`) predictions are reported everywhere, and the primary ratio $R = \Delta T(300\,\mu\mathrm{s})/\Delta T(10\,\mathrm{ms})$ cancels $\eta_{\mathrm{deliv}}$ identically (`0.7669` in both). Global PDE energy conservation holds to $< 1.3\times 10^{-9}$ (1D) and $< 7.5\times 10^{-8}$ (2D); radiative loss is $1.0\text{--}1.5\%$ ($-0.02\text{ to }-0.43\,\mathrm{K}$).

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
- **Timed Spoken Narration Script:** [`deliverables/video_narration_105s.md`](deliverables/video_narration_105s.md) — 246 spoken words timed slide-by-slide across `0:00–1:45` (~140 wpm).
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
