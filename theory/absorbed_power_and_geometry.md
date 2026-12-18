# Optical Absorbed Power, Elliptical Beam Projection, and Holey $\mathrm{SiN_x}$ Specimen Geometry

**Challenge 2.9 — Microscopy Hackathon 3:** *How does pulse width change laser heating in a TEM?*  
**Author:** Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India  

---

## 1. Verified Experimental Geometry and Primary-Source Optical Conventions

All geometric and optical conventions are cross-verified across four primary sources: (i) the Challenge 2.9 starter package (`start-here.html` and `published-exposure-metadata.csv`, records `S1-c` and `S2-c`), (ii) the linked Waviks Vesta beam-characterization paper by Wu, Liu *et al.*, *Microsc. Microanal.* **24**, 647–656 (2018) (`par.nsf.gov/servlets/purl/10084719#page=4`), (iii) Liu *et al.*, *ACS Nano* **15**, 8638–8652 (2021) and Supporting Information (`10.1021/acsnano.1c00571.s001`, Note S1 and Fig. S10), and (iv) Chenze Liu's open UTK companion dissertation (Sections 2.2, 2.5, and Chapter 3).

### 1.1 Holey Silicon Nitride TEM Grid Architecture
- **Membrane support:** Commercial Ted Pella PELCO holey $\mathrm{Si_3N_4}$ ($\mathrm{SiN_x}$) TEM grids (`21712-5` with window-wide CVD monolayer graphene; `21535-10` with PMMA-transferred CVD monolayer $\mathrm{MoSe_2}$ triangular crystals of $\sim 30\,\mu\mathrm{m}$ edge length).
- **Membrane thickness:** $t_{\mathrm{SiNx}} = 200\,\mathrm{nm} = 2.00\times 10^{-7}\,\mathrm{m}$.
- **Suspended circular aperture diameter & radius:** $d_{\mathrm{hole}} = 2.5\,\mu\mathrm{m} \implies r_{\mathrm{hole}} = 1.25\,\mu\mathrm{m} = 1.25\times 10^{-6}\,\mathrm{m}$ (single-hole area $A_{\mathrm{hole}} = \pi r_{\mathrm{hole}}^2 = 4.90874\,\mu\mathrm{m}^2 = 4.90874\times 10^{-12}\,\mathrm{m}^2$).
- **Square-lattice hole pitch:** $p = 4.5\,\mu\mathrm{m} = 4.50\times 10^{-6}\,\mathrm{m}$ (unit-cell area $A_{\mathrm{cell}} = p^2 = 20.25\,\mu\mathrm{m}^2$).
- **Geometric open-area porosity & solid-web fraction:**
  $$\phi \equiv \frac{\pi r_{\mathrm{hole}}^2}{p^2} = \frac{\pi (1.25)^2}{(4.5)^2} = 0.242407 \;\;(24.24\%), \qquad 1 - \phi = 0.757593 \;\;(75.76\%\text{ solid }\mathrm{SiN_x}\text{ web}).$$
- **Freestanding window dimensions:** $W_x \times W_y = 0.5\,\mathrm{mm} \times 0.5\,\mathrm{mm}$ anchored to a thick silicon chip frame ($R_{\mathrm{sink,inscribed}} = 250\,\mu\mathrm{m}$, equal-area disk radius $R_{\mathrm{sink,eq}} = 500/\sqrt{\pi} = 282.1\,\mu\mathrm{m}$; local off-center hole position within the window yields $R_{\mathrm{sink}} \in [150,\, 282]\,\mu\mathrm{m}$).

### 1.2 Resolution of Beam Spot Dimensions ($5.2\,\mu\mathrm{m} \times 3.7\,\mu\mathrm{m}$), $1/e^2$ vs. FWHM, and $40^\circ$ Tilt Projection
In `published-exposure-metadata.csv`, the laser spot dimensions at $\lambda = 785\,\mathrm{nm}$ (`grid_tilt_deg = 40`) are listed as `reported_spot_a_um = 5.2` and `reported_spot_b_um = 3.7`, and `start-here.html` explicitly links Wu, Liu *et al.* (2018) page 650 as the **Beam-radius reference**. Inspecting Eq. (1) and Table 1 of Wu, Liu *et al.* (2018) (reproduced identically as Eq. 2.1 and Table 2.1 on pp. 27–29 of the UTK companion dissertation) resolves every potential optical convention ambiguity:

1. **Radii vs. Diameters and $1/e^2$ vs. FWHM:** Table 1 of Wu *et al.* (2018) explicitly defines:
   - $w_x = b = 3.7\,\mu\mathrm{m}$: **Laser $1/e^2$ irradiance radius — $x$ (minor semi-axis)**,
   - $w_y = a = 5.2\,\mu\mathrm{m}$: **Laser $1/e^2$ irradiance radius — $y$ (major semi-axis)**,
   with normalized specimen-plane surface irradiance profile
   $$I(x, y) = \frac{2 P_0}{\pi w_x w_y}\,\exp\!\left(-\frac{2 x^2}{w_x^2} - \frac{2 y^2}{w_y^2}\right), \qquad \iint_{\mathbb{R}^2} I(x, y)\,dx\,dy = P_0,$$
   where $P_0$ $[\mathrm{W}]$ is the total optical power incident on the specimen plane. (For reference, the corresponding $1/e^2$ irradiance *diameters* are $2w_x = 7.4\,\mu\mathrm{m}$ and $2w_y = 10.4\,\mu\mathrm{m}$, and the FWHM irradiance *diameters* are $\sqrt{2\ln 2}\,w_x = 4.356\,\mu\mathrm{m}$ and $\sqrt{2\ln 2}\,w_y = 6.123\,\mu\mathrm{m}$, consistent with $1\times$ re-imaging of a $5\,\mu\mathrm{m}$ mode-field-diameter single-mode fiber at a $10\,\mathrm{mm}$ working distance.)
2. **Tilt Projection Verification — Zero Double-Counting:** The Waviks photon delivery probe is mounted on the EDS port orthogonal to the TEM electron column. At normal optical incidence, the beam is circular with $1/e^2$ radius $w_0 = 3.7\,\mu\mathrm{m}$. Tilting the TEM stage projects the circular cross-section onto the specimen plane into an ellipse elongated along the tilt-projection axis $y$:
   - In Wu *et al.* (2018), stage tilt $\approx 45^\circ$ gave $w_y = w_0 / \cos(45^\circ) = 3.7 / 0.7071 = 5.23\,\mu\mathrm{m} \approx 5.2\,\mu\mathrm{m}$ (dissertation p. 28: *"exhibits the elliptical irradiation profile on the sample surface caused by the ~45° sample tilt"*).
   - In Liu *et al.* (2021), the stage tilt was $\alpha_{\mathrm{tilt}} = 40^\circ$, and the authors retained the characterized specimen-plane ellipse semi-axes $(a, b) = (w_y, w_x) = (5.2\,\mu\mathrm{m},\, 3.7\,\mu\mathrm{m})$ (*"The grid is tilted at $\alpha = 40^\circ$, a 785-nm fiber laser is focused to an ellipse ($a = 5.2\,\mu\mathrm{m}$ and $b = 3.7\,\mu\mathrm{m}$) onto the silicon nitride grid"*).
   - **Rule:** Because $w_y = 5.2\,\mu\mathrm{m}$ **already includes** the oblique tilt projection onto the specimen surface, dividing $5.2\,\mu\mathrm{m}$ by $\cos(40^\circ)$ or $\cos(50^\circ)$ a second time would double-count tilt and is strictly forbidden. To account for minor geometric variation between a $40^\circ$ vs. $50^\circ$ optical incidence angle ($3.7/\cos 40^\circ = 4.830\,\mu\mathrm{m}$ vs. $3.7/\cos 50^\circ = 5.756\,\mu\mathrm{m}$), we retain $(w_x, w_y) = (3.7, 5.2)\,\mu\mathrm{m}$ as the exact verified nominal convention and include $w_y \in [4.83, 5.76]\,\mu\mathrm{m}$ in our geometric sensitivity check (Table 1).

---

## 2. Exact Spatial Partition of Beam Power Across the Holey Membrane

For a circular suspended hole of radius $r_{\mathrm{hole}} = 1.25\,\mu\mathrm{m}$ centered at $(x_0, y_0)$ relative to the laser peak $(0,0)$, the fraction of incident specimen-plane power intersecting the hole is:

$$f_{\mathrm{hole}}(x_0, y_0) = \iint_{(x-x_0)^2 + (y-y_0)^2 \le r_{\mathrm{hole}}^2} \frac{2}{\pi w_x w_y}\,\exp\!\left(-\frac{2 x^2}{w_x^2} - \frac{2 y^2}{w_y^2}\right) dx\,dy.$$

### 2.1 Central Hole, Neighboring Holes ($4.5\,\mu\mathrm{m}$ Pitch), and Supported $\mathrm{SiN_x}$ Web
Evaluating the 2D quadrature to 6 significant figures over the $p = 4.5\,\mu\mathrm{m}$ square lattice of $2.5\,\mu\mathrm{m}$ holes yields Table 1.

**Table 1. Incident Gaussian Power Partition Across Central Hole, Neighboring Holes, and Solid $\mathrm{SiN_x}$ Web**

| Beam Convention / Sensitivity Case | $(w_x,\, w_y)$ ($\mu\mathrm{m}$) | Central Hole Fraction $f_{\mathrm{hole}}(0,0)$ | Neighboring Holes $\sum_{(m,n)\neq(0,0)} f_{m,n}$ | Solid $\mathrm{SiN_x}$ Web Fraction $f_{\mathrm{web}}$ | Rim-to-Center Irradiance $(I_x/I_0,\, I_y/I_0)$ | Hole-Mean / Peak $\langle I\rangle_{\mathrm{hole}}/I_0$ |
|---|---|---:|---:|---:|---:|---:|
| **Verified Nominal ($1/e^2$ radii on tilted grid)** | **$(3.70,\, 5.20)$** | **$0.149265$ ($14.93\%$)** | **$0.105064$ ($10.51\%$)** | **$0.745671$ ($74.57\%$)** | **$(0.7959,\, 0.8909)$** | **$0.9190$** |
| Incidence check $\theta_{\mathrm{inc}} = 40^\circ$ ($w_y = 3.7/\cos 40^\circ$) | $(3.70,\, 4.830)$ | $0.159972$ ($16.00\%$) | $0.095037$ ($9.50\%$) | $0.744991$ ($74.50\%$) | $(0.7959,\, 0.8746)$ | $0.9148$ |
| Incidence check $\theta_{\mathrm{inc}} = 50^\circ$ ($w_y = 3.7/\cos 50^\circ$) | $(3.70,\, 5.756)$ | $0.135556$ ($13.56\%$) | $0.118417$ ($11.84\%$) | $0.746028$ ($74.60\%$) | $(0.7959,\, 0.9100)$ | $0.9239$ |
| Misalignment $(\Delta x, \Delta y) = (0.5, 0)\,\mu\mathrm{m}$ | $(3.70,\, 5.20)$ | $0.144486$ ($14.45\%$) | — | — | — | $0.8896$ |
| Misalignment $(\Delta x, \Delta y) = (1.0, 0)\,\mu\mathrm{m}$ | $(3.70,\, 5.20)$ | $0.131040$ ($13.10\%$) | — | — | — | $0.8068$ |
| Misalignment $(\Delta x, \Delta y) = (1.0, 1.0)\,\mu\mathrm{m}$ | $(3.70,\, 5.20)$ | $0.122210$ ($12.22\%$) | — | — | — | $0.7524$ |
| *Diagnostic only:* Untilt circular ($w = 3.7\,\mu\mathrm{m}$) | $(3.70,\, 3.70)$ | $0.204090$ ($20.41\%$) | $0.061739$ ($6.17\%$) | $0.734170$ ($73.42\%$) | $(0.7959,\, 0.7959)$ | $0.8941$ |
| *Diagnostic only:* Misread as FWHM diameters | $(3.142,\, 4.416)^*$ | $0.200440$ ($20.04\%$) | $0.074094$ ($7.41\%$) | $0.725466$ ($72.55\%$) | $(0.7287,\, 0.8520)$ | $0.8902$ |
| *Diagnostic only:* Misread as $1/e^2$ diameters | $(1.85,\, 2.60)$ | $0.471453$ ($47.15\%$) | $0.007389$ ($0.74\%$) | $0.521159$ ($52.12\%$) | $(0.4013,\, 0.6298)$ | $0.7257$ |

*\*Note on area-preserving axisymmetric equivalence:* Defining the geometric-mean $1/e^2$ radius $w_{\mathrm{eff}} \equiv \sqrt{w_x w_y} = \sqrt{3.7 \times 5.2} = 4.38634\,\mu\mathrm{m}$ preserves peak irradiance $I_0 = \frac{2 P_0}{\pi w_{\mathrm{eff}}^2} = 3.3095\times 10^{10}\,P_0$ $[\mathrm{W\,m^{-2}}]$ ($3.045\times 10^8\,\mathrm{W\,m^{-2}} = 30.45\,\mathrm{kW\,cm^{-2}}$ at $P_0 = 9.2\,\mathrm{mW}$) identically and yields $f_{\mathrm{hole,axisym}} = 1 - \exp(-2 r_{\mathrm{hole}}^2 / w_{\mathrm{eff}}^2) = 0.149918$, matching the exact 2D elliptical integral $0.149265$ to within **$0.44\%$ relative**! Notice also that the total fraction of beam power falling on *all* open holes ($0.1493 + 0.1051 = 0.2543$, or $0.2472$ for diagonal lattice orientation) closely tracks the unit-cell porosity $\phi = 0.2424$, leaving $f_{\mathrm{web}} \approx 74.6\%$ of the laser beam incident on the surrounding coated $\mathrm{SiN_x}$ web.

---

## 3. Multilayer Coherent Thin-Film Optics vs. Additive Absorptance at $785\,\mathrm{nm}$

### 3.1 Optical Constants and Two Key Interference Phenomena
In `published-exposure-metadata.csv` and Note S1, single-layer $785\,\mathrm{nm}$ ($1.5794\,\mathrm{eV}$) absorptances are given as:
- **Monolayer CVD graphene** ($d_{\mathrm{Gr}} = 0.335\,\mathrm{nm}$): $\alpha_{\mathrm{Gr}} = 2.30\%$ ($\pi e^2 / \hbar c \approx 2.293\%$; Nair *et al.*, *Science* 2008; Weber *et al.*, *Appl. Phys. Lett.* 2010, $n_{\mathrm{Gr}} \approx 2.77 + 1.585 i$).
- **Monolayer CVD $\mathrm{MoSe_2}$** ($d_{\mathrm{MoSe2}} = 0.646\,\mathrm{nm}$): $\alpha_{\mathrm{MoSe2}} \in [5.0\%,\, 7.0\%]$, nominal $6.00\%$ (Li *et al.*, *Phys. Rev. B* **90**, 205422, 2014, near the $1.55\text{--}1.58\,\mathrm{eV}$ A-exciton transition; $n_{\mathrm{MoSe2}} \approx 4.35 + 1.423 i$ nominal, $k \in [1.173, 1.678]$).
- **As-deposited amorphous $\mathrm{WSe}_x$ precursor** ($40$ PLD shots in vacuum, $\mathrm{Se/W} \approx 4.2$, sufficient for a continuous $1\mathrm{L}\text{--}1.5\mathrm{L}$ equivalent film, $d_{\mathrm{WSe}_x} \approx 0.85\,\mathrm{nm}$): $\alpha_{\mathrm{WSe}_x} \approx 5.00\%$ (measured by UV-Vis at $785\,\mathrm{nm}$ on a 40-shot quartz witness, Note S1; $n_{\mathrm{WSe}_x} \approx 3.80 + 1.021 i$).
- **Bare $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ membrane** ($d_{\mathrm{SiNx}} = 200\,\mathrm{nm}$): $\alpha_{\mathrm{SiNx}} \approx 0.020\%$ (Stewart & Jones 1988; Tsai *et al.* 1993; $n_{\mathrm{SiNx}} \approx 2.01 + 4.9\times 10^{-5} i$).

Solving the exact $2\times 2$ Abeles Transfer Matrix Method (TMM) for unpolarized fiber-delivered $785\,\mathrm{nm}$ light (equal average of TE/$s$ and TM/$p$ polarizations) at normal ($\theta_{\mathrm{inc}} = 0^\circ$) and oblique ($\theta_{\mathrm{inc}} = 40^\circ\text{--}50^\circ$) incidence reveals two important thin-film optical effects:

1. **Tinkham Coherent Local-Field Screening vs. Oblique-Incidence Compensation:** For stacked ultrathin sheets ($d \ll \lambda$) suspended in vacuum with dimensionless sheet optical admittances $\tilde{y}_m = -\frac{2\pi i}{\lambda}(\varepsilon_m - 1)d_m$, total normal-incidence absorptance is $A(0^\circ) = \frac{4\,\mathrm{Re}(\tilde{y}_1 + \tilde{y}_2)}{|2 + \tilde{y}_1 + \tilde{y}_2|^2}$. Because $|2 + \tilde{y}_1 + \tilde{y}_2|^2 > |2 + \tilde{y}_1|^2$, coherent dielectric screening slightly reduces normal-incidence bilayer absorptance below the naive sum $\alpha_1 + \alpha_2$ ($7.065\%$ vs. $7.300\%$ for $\mathrm{a\text{-}WSe}_x/\text{Gr}$; $10.356\%$ vs. $11.000\%$ for $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$). However, at oblique incidence ($\theta_{\mathrm{inc}} = 40^\circ\text{--}50^\circ$), the longer optical path / $s$-wave impedance projection increases unpolarized sheet absorptance by $+3\%$ to $+6\%$ relative, returning the coherent TMM absorptance almost right onto the additive estimate!
2. **Half-Wave ($\lambda/2$) Fabry-Pérot Absentee-Layer Resonance of $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ at $785\,\mathrm{nm}$:** Crucially, both the 2D monolayer ($0.5\times 0.5\,\mathrm{mm}$ graphene sheet or $30\,\mu\mathrm{m}$ $\mathrm{MoSe_2}$ domain) and the blanket-deposited PLD $\mathrm{a\text{-}WSe}_x$ precursor coat **not only** the suspended $2.5\,\mu\mathrm{m}$ holes **but also** the surrounding $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ web! At $\lambda = 785\,\mathrm{nm}$, the optical thickness of the $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ slab is
   $$n_{\mathrm{SiNx}}\,d_{\mathrm{SiNx}} = 2.01 \times 200\,\mathrm{nm} = 402\,\mathrm{nm} \approx 0.512\,\lambda \qquad \left(\text{and at } \theta_{\mathrm{inc}} = 40^\circ\text{:} \;\; n_{\mathrm{SiNx}} d_{\mathrm{SiNx}} \cos\theta_t = 380\,\mathrm{nm} \approx 0.484\,\lambda\right).$$
   Because a half-wave dielectric slab ($n d \cos\theta_t \approx \lambda/2$) has round-trip phase $2\delta \approx 2\pi$, it acts as an **optical absentee layer**: front and back Fresnel reflections interfere destructively, leaving the surface electric-field intensity $|E(0^+)|^2 / |E_{\mathrm{inc}}|^2 \approx 1.00$. Consequently, the coated $\mathrm{SiN_x}$ web absorbs virtually the **same** local fraction of incident light as the suspended aperture (Table 2), depositing $\sim 85\%$ of total absorbed beam energy onto the surrounding coated web/neighboring holes where it drives the logarithmic radial temperature rise of the $\mathrm{SiN_x}$ support rim!

**Table 2. Exact Coherent Transfer-Matrix (TMM) vs. Additive Absorptance at $\lambda = 785\,\mathrm{nm}$**

| Multilayer Stack Configuration | Naive Additive Sum | Coherent TMM ($\theta = 0^\circ$) | Coherent TMM ($\theta = 40^\circ$) | Coherent TMM ($\theta = 50^\circ$) | Adopted Nominal [Bounds] |
|---|---:|---:|---:|---:|---:|
| Bare $1\mathrm{L}$ Graphene (suspended) | $2.300\%$ | $2.300\%$ | $2.382\%$ | $2.522\%$ | $2.38\%$ $[2.20\%,\, 2.55\%]$ |
| Bare $1\mathrm{L}\;\mathrm{MoSe_2}$ (suspended, low / nom / high) | $5.0 / 6.0 / 7.0\%$ | $5.00 / 6.00 / 7.00\%$ | $5.15 / 6.18 / 7.20\%$ | $5.42 / 6.48 / 7.54\%$ | $6.18\%$ $[5.00\%,\, 7.50\%]$ |
| Bare $\mathrm{a\text{-}WSe}_x$ precursor (40 PLD shots) | $5.000\%$ | $5.000\%$ | $5.155\%$ | $5.421\%$ | $5.16\%$ $[4.00\%,\, 6.20\%]$ |
| Bare $200\,\mathrm{nm}\;\mathrm{SiN_x}$ support | $0.020\%$ | $0.020\%$ | $0.021\%$ | $0.022\%$ | $0.021\%$ $[0.01\%,\, 0.05\%]$ |
| **Suspended $\mathrm{a\text{-}WSe}_x / 1\mathrm{L}\;\text{Graphene}$ (Case 1 hole)** | **$7.300\%$** | **$7.065\%$** | **$7.271\%$** | **$7.618\%$** | **$7.27\%$ $[6.20\%,\, 8.20\%]$** |
| **Supported $\mathrm{a\text{-}WSe}_x / 1\mathrm{L}\;\text{Graphene} / 200\,\mathrm{nm}\;\mathrm{SiN_x}$** | **$7.320\%$** | **$6.989\%$** | **$7.267\%$** | **$7.441\%$** | **$7.27\%$ $[6.20\%,\, 8.20\%]$** |
| **Suspended $\mathrm{a\text{-}WSe}_x / 1\mathrm{L}\;\mathrm{MoSe_2}$ (Cases 2–3 hole)** | **$11.000\%$** | **$10.356\%$** | **$10.603\%$** | **$11.018\%$** | **$10.60\%$ $[9.20\%,\, 12.20\%]$** |
| **Supported $\mathrm{a\text{-}WSe}_x / 1\mathrm{L}\;\mathrm{MoSe_2} / 200\,\mathrm{nm}\;\mathrm{SiN_x}$** | **$11.020\%$** | **$10.202\%$** | **$10.649\%$** | **$10.917\%$** | **$10.65\%$ $[9.20\%,\, 12.20\%]$** |
| Supported Bare $1\mathrm{L}\;\mathrm{MoSe_2} / 200\,\mathrm{nm}\;\mathrm{SiN_x}$ ($77\,\mathrm{K}$ CW) | $6.020\%$ | $5.945\%$ | $6.166\%$ | $6.307\%$ | $6.17\%$ $[5.00\%,\, 7.50\%]$ |

---

## 4. Reported Nominal Power vs. Specimen-Plane Delivered Power ($\eta_{\mathrm{deliv}}$)

A crucial experimental detail in `published-exposure-metadata.csv` is that `reported_laser_power_mW` is populated (`9.2`), whereas **`specimen_plane_pulse_power_mW` is explicitly left blank**, and `start-here.html` instructs: *"Use the reported power as nominal pulse-on power ... Explain how your assumptions about absorbed power and heat loss affect the ranges."*

### 4.1 Physical Origin of Specimen-Plane Coupling Uncertainty
In the Waviks Vesta TEM optical delivery system (Wu *et al.* 2018, Fig. 1), the $785\,\mathrm{nm}$ diode laser is housed in an external control unit and routed through $\sim 10\,\mathrm{m}$ of single-mode optical fiber, a vacuum flange feedthrough, and an in-vacuo $1\times$ objective assembly at $10\,\mathrm{mm}$ working distance, aligned via a 3-axis nanomanipulator onto a $40^\circ$-tilted $2.5\,\mu\mathrm{m}$ hole. Consequently, actual specimen-plane incident power $P_{\mathrm{spec}} \equiv \eta_{\mathrm{deliv}}\,P_{\mathrm{nom}}$ can differ from reported console/source power $P_{\mathrm{nom}} = 9.2\,\mathrm{mW}$ due to:
1. Optical transmission losses across fiber connectors, vacuum feedthrough, and objective lenses (plus any protective window deposition over repeated PLD/laser campaigns),
2. Residual sub-micron lateral or defocus offset $(\Delta x, \Delta y, \Delta z)$ between the invisible $785\,\mathrm{nm}$ optical spot centroid and the electron-beam-imaged $2.5\,\mu\mathrm{m}$ hole (Table 1 shows a $1.0\text{--}1.5\,\mu\mathrm{m}$ lateral offset lowers local hole irradiance by $12\text{--}25\%$, while a $1.5\,\mu\mathrm{m}$ defocus broadens $w_x, w_y$ and lowers peak irradiance proportionally).

### 4.2 Quantitative Absorbed Power Budget (Unfitted $\eta_{\mathrm{deliv}} = 1$ vs. CW-Calibrated $\eta_{\mathrm{deliv}}$)
To maintain complete physical transparency without circularity, we report absorbed powers at $P_{\mathrm{nom}} = 9.2\,\mathrm{mW}$ under two clearly separated tiers:
1. **Unfitted Upper-Delivery Reference ($\eta_{\mathrm{deliv}} = 1.00$, $P_{\mathrm{spec}} = 9.20\,\mathrm{mW}$):**
   - **Case 1 ($\mathrm{a\text{-}WSe}_x/\text{Graphene}$, $\alpha = 7.27\%$):** Central suspended hole absorbs $P_{\mathrm{abs,hole}} = 9.20\,\mathrm{mW} \times 0.149265 \times 0.07271 = \mathbf{99.85\,\mu\mathrm{W}}$; full Gaussian spot (holes + coated $\mathrm{SiN_x}$ web) absorbs $P_{\mathrm{abs,tot}} = \mathbf{668.7\,\mu\mathrm{W}}$.
   - **Cases 2 & 3 ($\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$, $\alpha_{\mathrm{hole}} = 10.60\%, \alpha_{\mathrm{web}} = 10.65\%$):** Central suspended hole absorbs $P_{\mathrm{abs,hole}} = 9.20\,\mathrm{mW} \times 0.149265 \times 0.10603 = \mathbf{145.6\,\mu\mathrm{W}}$; full Gaussian spot (lies wholly within the $30\,\mu\mathrm{m}$ $\mathrm{MoSe_2}$ domain) absorbs $P_{\mathrm{abs,tot}} = \mathbf{978.7\,\mu\mathrm{W}}$.
2. **CW-Calibrated Optical-to-Thermal Coupling Factor ($\eta_{\mathrm{deliv}} = 0.2623$ nominal, CW-consistent physical range $[0.0886,\, 0.6909]$, $P_{\mathrm{spec}} = 2.413\,\mathrm{mW}$ nominal):**
   As derived in `material_properties_and_transport.md` Section 4.2 (and recorded in `parameters_table.json` under `eta_deliv_cw_fitted`), matching the independent $77\,\mathrm{K}$ bare $\mathrm{MoSe_2}$ $\mathrm{CW}$ EELS slope of $17.00\,\mathrm{K/mW}$ (`figure-s10-cw-mose2-eels.csv`) on the identical TEM/laser hardware with physical thin-film conductivities ($\kappa_{\mathrm{MoSe2,77K}} = 54.0\,\mathrm{W\,m^{-1}\,K^{-1}}$ $[35.0,\, 80.0]$, $\kappa_{\mathrm{SiNx,77K}} = 7.0\,\mathrm{W\,m^{-1}\,K^{-1}}$ $[3.0,\, 11.5]$) yields $\eta_{\mathrm{deliv}} = 0.2623$ ($[0.0886,\, 0.6909]$), corresponding at $P_{\mathrm{nom}} = 9.20\,\mathrm{mW}$ to:
   - **Case 1 ($\mathrm{a\text{-}WSe}_x/\text{Graphene}$):** $P_{\mathrm{abs,hole}} = \mathbf{26.19\,\mu\mathrm{W}}$ (CW-consistent $\eta_{\mathrm{deliv}}$ range $8.85\text{--}68.98\,\mu\mathrm{W}$; joint $(\eta_{\mathrm{deliv}}, f_{\mathrm{hole}}, \alpha)$ range $6.18\text{--}83.40\,\mu\mathrm{W}$); $P_{\mathrm{abs,tot}} = \mathbf{175.4\,\mu\mathrm{W}}$.
   - **Cases 2 & 3 ($\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$):** $P_{\mathrm{abs,hole}} = \mathbf{38.19\,\mu\mathrm{W}}$ (CW-consistent $\eta_{\mathrm{deliv}}$ range $12.90\text{--}100.6\,\mu\mathrm{W}$; joint $(\eta_{\mathrm{deliv}}, f_{\mathrm{hole}}, \alpha)$ range $9.17\text{--}124.0\,\mu\mathrm{W}$); $P_{\mathrm{abs,tot}} = \mathbf{256.7\,\mu\mathrm{W}}$.

**Invariance Theorem for Pulse-Width Comparison:** In any linear passive model (and to within $< 1.5\%$ even including $T^4$ radiation up to $1200\,\mathrm{K}$), $\eta_{\mathrm{deliv}}$ and $\alpha$ scale $\Delta T(300\,\mu\mathrm{s})$ and $\Delta T(10\,\mathrm{ms})$ by the **identical multiplicative constant**, leaving the end-of-pulse ratio $R = \Delta T(300\,\mu\mathrm{s})/\Delta T(10\,\mathrm{ms})$ completely invariant to uncertainty in specimen-plane delivered power!
