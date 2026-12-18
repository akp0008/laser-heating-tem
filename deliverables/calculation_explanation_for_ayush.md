# Complete Physics & Calculation Walkthrough: Laser Pulse-Width Heating in a TEM

**Prepared for:** Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India  
**Challenge:** Microscopy Hackathon 3 — Challenge 2.9 (*"How does pulse width change laser heating in a TEM?"*, proposed by Ben Wolf, Waviks, Inc.)

---

## 1. Executive Physical Picture (The "One-Minute Defense")

When a $785\,\mathrm{nm}$ diode laser ($P_{\mathrm{nom}} = 9.2\,\mathrm{mW}$) irradiates an amorphous $\mathrm{WSe}_x$ precursor film supported on a suspended 2D monolayer (graphene or $\mathrm{MoSe_2}$) over a $2.5\,\mu\mathrm{m}$ circular hole in a $200\,\mathrm{nm}$ holey $\mathrm{SiN_x}$ TEM grid ($4.5\,\mu\mathrm{m}$ pitch, $0.5 \times 0.5\,\mathrm{mm}$ window, $40^\circ$ tilt), shortening the rectangular pulse width by **$33.3\times$** (from $t_2 = 10\,\mathrm{ms}$ to $t_1 = 300\,\mu\mathrm{s}$) reduces delivered pulse energy ($E = P t_p$) by **$33.3\times$**, **but reduces peak temperature rise $\Delta T_{\mathrm{peak}}$ by only $17.5\%$ at the hole center ($23.3\%$ hole-averaged; paired ratio $R_{\mathrm{center}} = 0.825 \in [0.689, 0.963]$, $R_{\mathrm{mean}} = 0.767 \in [0.643, 0.941]$)**.

**Why?** Because heat transport in this TEM architecture is governed by **two separated spatial/temporal scales**:
1. **Ultra-fast local hole equilibration ($\tau_{\mathrm{hole}} = 43.1\,\mathrm{ns}$ on $\mathrm{MoSe_2}$, $1.86\,\mathrm{ns}$ on graphene):** Across the $r_{\mathrm{hole}} = 1.25\,\mu\mathrm{m}$ suspended aperture, heat capacity is minuscule ($C_{\mathrm{hole}} = 1.57\times 10^{-14}\,\mathrm{J\,K^{-1}}$), so the intra-hole radial temperature drop $\Delta T_{\mathrm{hole\to rim}}$ reaches $100\%$ steady state within **$< 0.2\,\mu\mathrm{s}$** — $1500\times$ shorter than a $300\,\mu\mathrm{s}$ pulse!
2. **Logarithmic 2D radial spreading across the $200\,\mathrm{nm}$ porous $\mathrm{SiN_x}$ support ($\tau_{\mathrm{spot}} = 0.76\,\mu\mathrm{s} \to \tau_{\mathrm{window}} = 3.40\,\mathrm{ms}$):** Because $85.07\%$ of the elliptical Gaussian beam ($1/e^2$ radii $3.7\,\mu\mathrm{m} \times 5.2\,\mu\mathrm{m}$) lands outside the central $2.5\,\mu\mathrm{m}$ hole on the coated $\mathrm{SiN_x}$ web ($74.57\%$) and neighboring holes ($10.51\%$), the $\mathrm{SiN_x}$ rim itself heats up. On a 2D sheet of diffusivity $D_{\mathrm{sup}} = 3.18\times 10^{-6}\,\mathrm{m^2\,s^{-1}}$, radial diffusion reaches $L_{\mathrm{diff}}(300\,\mu\mathrm{s}) = \sqrt{4 D_{\mathrm{sup}} t_1} = 61.7\,\mu\mathrm{m}$ at $300\,\mu\mathrm{s}$ ($\sim 66\text{--}68\%$ of the full logarithmic rise out to the $R_{\mathrm{sink}} = 250\,\mu\mathrm{m}$ silicon frame, whereas $L_{\mathrm{diff}}(10\,\mathrm{ms}) = 356\,\mu\mathrm{m} > R_{\mathrm{sink}}$ saturates the window).

Combining the $100\%$-saturated hole jump with the $\sim 66\%$-saturated support rise ($R_{\mathrm{rim}} = 0.657$) yields $R_{\mathrm{center}} = 0.825$ and $R_{\mathrm{mean}} = 0.767$. Thus, switching to $300\,\mu\mathrm{s}$ at $9.2\,\mathrm{mW}$ **decouples peak temperature from dwell time**: it preserves $\sim 77\text{--}83\%$ of peak temperature rise while slashing total thermal impulse by **$33.3\times$**, pulse-on thermal dose by **$45.1\times$**, and Arrhenius kinetic dose ($E_a = 1.0\,\mathrm{eV}$) by **$256\times$**.

---

## 2. Step-by-Step Mathematical Derivations & Verified Solver Checks

### Step 1: Single-Mode Lumped Energy Balance (`theory/analytical_model_15min.md`)
Starting from linear energy conservation for temperature rise $\Delta T(t) \equiv T(t) - T_0$ ($T_0 = 298.0\,\mathrm{K}$):
$$C \frac{d(\Delta T)}{dt} = P_{\mathrm{abs}}(t) - G\,\Delta T(t), \qquad \Delta T(0) = 0, \qquad \tau \equiv \frac{C}{G}.$$
For a rectangular pulse $P_{\mathrm{abs}}(t) = P_{\mathrm{abs}}\,\mathbf{1}_{0 \le t \le t_p}$, multiplying by the integrating factor $e^{t/\tau}$ yields:
- **Heating ($0 \le t \le t_p$):** $\Delta T(t) = \frac{P_{\mathrm{abs}}}{G}\left(1 - e^{-t/\tau}\right)$, peaking at $t = t_p$.
- **Cooling ($t > t_p$):** $\Delta T(t) = \Delta T(t_p)\,e^{-(t - t_p)/\tau}$.
- **Four mandatory sanity checks (verified to $< 10^{-9}$ in `tests/test_laser_tem.py` and `results/independent_verification.json`):**
  1. *Zero power:* $P_{\mathrm{abs}} = 0 \implies \Delta T(t) \equiv 0$ ($T(t) \equiv 298.000\,\mathrm{K}$, max deviation $0.0\,\mathrm{K}$).
  2. *Short-time adiabatic slope ($t \ll \tau$):* $\left.\frac{d\Delta T}{dt}\right|_{0^+} = \frac{P_{\mathrm{abs}}}{C}$ (purely capacitive, independent of $G$).
  3. *Steady state ($t_p \gg \tau$):* $\Delta T_{\mathrm{ss}} = \frac{P_{\mathrm{abs}}}{G}$ (purely conductive, independent of $C$).
  4. *Global energy conservation:* $G \int_0^\infty \Delta T(t)\,dt = P_{\mathrm{abs}} t_p = E_{\mathrm{abs}}$ identically for all $\tau > 0$ (PDE energy residual $\le 1.2\times 10^{-9}$).

### Step 2: Single-Mode Pulse-Width Ratio $R(\tau)$ and Exact Thresholds
For $t_1 = 300\,\mu\mathrm{s}$ ($3\times 10^{-4}\,\mathrm{s}$) vs. $t_2 = 10\,\mathrm{ms}$ ($10^{-2}\,\mathrm{s}$) at identical $P_{\mathrm{abs}}$ and $G$:
$$R(\tau) = \frac{\Delta T(t_1)}{\Delta T(t_2)} = \frac{1 - \exp(-0.0003/\tau)}{1 - \exp(-0.010/\tau)}.$$
- Since $u \mapsto (e^u - 1)/u$ is strictly increasing for $u > 0$, $\frac{dR}{d\tau} < 0$ strictly on $(0,\infty)$, mapping $\tau \in (0,\infty)$ bijectively onto $R \in (t_1/t_2, 1) = (0.03, 1)$.
- Exact numerical roots $\tau_\delta$ for fractional peak reduction $\delta = 1 - R(\tau_\delta)$ (closed-form $\tau_\delta \approx -t_1/\ln\delta$ accurate to $< 10^{-4}$ for $\delta \le 0.75$):
  - $1\%$ drop ($R=0.99$): $\tau = \mathbf{65.144\,\mu\mathrm{s}}$ \quad $\cdot$ \quad $5\%$ drop ($R=0.95$): $\tau = \mathbf{100.142\,\mu\mathrm{s}}$
  - $10\%$ drop ($R=0.90$): $\tau = \mathbf{130.288\,\mu\mathrm{s}}$ \quad $\cdot$ \quad $25\%$ drop ($R=0.75$): $\tau = \mathbf{216.404\,\mu\mathrm{s}}$
  - $50\%$ drop ($R=0.50$): $\tau = \mathbf{432.809\,\mu\mathrm{s}}$ \quad $\cdot$ \quad $75\%$ drop ($R=0.25$): $\tau = \mathbf{1.0429\,\mathrm{ms}}$ \quad $\cdot$ \quad $90\%$ drop ($R=0.10$): $\tau = \mathbf{2.9524\,\mathrm{ms}}$

### Step 3: Multi-Mode Passive Heat Equation & CW Non-Uniqueness
From the self-adjointness of $\mathcal{L}u = -\frac{1}{c}[\nabla\cdot(\kappa\nabla u) - \gamma u]$ on $L^2(\Omega; c\,d\mathbf{x})$, any collocated source/observation functional yields $\Delta T(t) = P \sum_i R_i (1 - e^{-t/\tau_i})$ with strictly non-negative modal resistances $R_i \ge 0$ (whereas disjoint remote sensors force $\sum_i R_i/\tau_i = 0 \implies$ at least one fast $R_k < 0$, creating S-shaped diffusive lag). Writing
$$R_{\mathrm{multi}}(t_1, t_2) = \sum_i w_i(t_2)\,R_{\mathrm{single}}(\tau_i), \qquad w_i(t_2) = \frac{R_i(1 - e^{-t_2/\tau_i})}{\sum_j R_j(1 - e^{-t_2/\tau_j})} \ge 0, \quad \sum_i w_i(t_2) = 1$$
proves two key theorems:
1. **Two-Band Non-Monotonic Bound:** If fast local modes ($\tau_f \ll t_1$) carry steady-state resistance share $f_{\mathrm{fast}}$ and slow support modes carry $f_{\mathrm{slow}} = 1 - f_{\mathrm{fast}}$, $R_{\mathrm{multi}}$ approaches $1$ both as $\tau_s \to 0^+$ *and* as $\tau_s \to \infty$ (because ultra-slow modes remain frozen out even at $10\,\mathrm{ms}$, so $w_{\mathrm{slow}}(t_2) \to 0$!), attaining a global minimum $> f_{\mathrm{fast}}$ at $\tau_s^* \approx 3\,\mathrm{ms}$.
2. **CW Non-Uniqueness Theorem:** Continuous-wave thermometry fixes only $R_{\mathrm{CW}} = \sum_i R_i$ ($\omega = 0$ DC impedance) and leaves heat capacities $C_i$ unconstrained; CW-matched passive models span the entire interval $R \in (0.03, 1)$ (illustrated by Models A, B2, B1, C in `fig3d`).

### Step 4: Optical Geometry, Elliptical Beam Overlap, and $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ Absentee Resonance
1. **Exact Beam Convention (Wu, Liu *et al.*, *Microsc. Microanal.* 24, 647, 2018 Table 1):** $w_x = 3.7\,\mu\mathrm{m}$ and $w_y = 5.2\,\mu\mathrm{m}$ are **$1/e^2$ irradiance radii on the tilted specimen plane** ($I(x,y) = \frac{2 P_0}{\pi w_x w_y} e^{-2x^2/w_x^2 - 2y^2/w_y^2}$). Because $w_y = 5.2\,\mu\mathrm{m}$ already projects $w_x = 3.7\,\mu\mathrm{m}$ onto the tilted grid, we never divide by $\cos 40^\circ$ a second time.
2. **2D Quadrature Over the $2.5\,\mu\mathrm{m}$ Hole ($r_h = 1.25\,\mu\mathrm{m}$) and $4.5\,\mu\mathrm{m}$ Pitch Array:**
   - Central hole overlap: $f_{\mathrm{hole}} = \mathbf{0.149265}$ ($14.93\%$; axisymmetric geometric-mean waist $w_{\mathrm{eff}} = \sqrt{w_x w_y} = 4.3863\,\mu\mathrm{m}$ gives $0.149918$, matching within $0.44\%$).
   - Neighboring holes: $0.105066$ ($10.51\%$); solid $\mathrm{SiN_x}$ web: $0.745669$ ($74.57\%$), closely tracking grid porosity $\phi = \pi r_h^2/p^2 = 0.242407$.
3. **Abeles Transfer-Matrix Thin-Film Optics at $\lambda = 785\,\mathrm{nm}$:**
   - Stacked ultrathin sheets experience slight Tinkham local-field screening at $0^\circ$ ($10.36\%$ vs. $11.00\%$ additive for $\mathrm{a\text{-}WSe}_x/\mathrm{MoSe_2}$), compensated by $+2.4\%$ unpolarized oblique enhancement at $40^\circ$, giving $\alpha_{\mathrm{Gr+WSe}_x} = \mathbf{7.271\%}$ and $\alpha_{\mathrm{MoSe2+WSe}_x} = \mathbf{10.603\%}$.
   - **Half-wave absentee resonance:** For $200\,\mathrm{nm}$ $\mathrm{SiN_x}$ ($n = 2.01$), $n d = 402\,\mathrm{nm} \approx 0.512\,\lambda$ ($380\,\mathrm{nm} \approx 0.484\,\lambda$ at $40^\circ$). Round-trip Fabry-Pérot phase $2\delta \approx 2\pi$ cancels slab reflections, so the precursor/2D coating on top of the $\mathrm{SiN_x}$ web absorbs **$10.649\%$** — virtually identical to the suspended hole!

### Step 5: CW $77\,\mathrm{K}$ Calibration Audit & Verified Multi-Scale PDE Results
1. **Tongay Vibronic Inversion (`figure-s10-cw-mose2-eels.csv`):** Linear regression gives $dE_A/dP = -5.777\,\mathrm{meV/mW}$ ($R^2 = 0.979$). Using $E_g(T) = E_g(0) - S\langle\hbar\omega\rangle[\coth(\langle\hbar\omega\rangle/2k_B T) - 1]$ ($S = 1.93, \langle\hbar\omega\rangle = 11.6\,\mathrm{meV}$) yields **$17.88\,\mathrm{K/mW}$** OLS ($16.65\,\mathrm{K/mW}$ origin-constrained; published $\sim 17.0\,\mathrm{K/mW}$).
2. **Explicit Fitted Parameter (`eta_deliv`):** Because `specimen_plane_pulse_power_mW` is unmeasured (blank in `published-exposure-metadata.csv`), unfitted lossless delivery ($\eta_{\mathrm{deliv}} = 1.0$) predicts **$64.37\,\mathrm{K/mW}$** hole-mean ($75.50\,\mathrm{K/mW}$ center) at $77\,\mathrm{K}$ ($\kappa_{\mathrm{MoSe2,77K}} = 54\,\mathrm{W\,m^{-1}\,K^{-1}}$, $\kappa_{\mathrm{SiNx,77K}} = 7.0\,\mathrm{W\,m^{-1}\,K^{-1}}$, porous factor $\eta_{\mathrm{por}} = \frac{1-\phi}{1+\phi} = 0.6098$). Using $\eta_{\mathrm{deliv}} = P_{\mathrm{spec}}/P_{\mathrm{nom}} = \mathbf{0.2623}$ (CW-consistent range $[0.0886, 0.6909]$; exact PDE inversion $0.2641$) yields **$16.89\,\mathrm{K/mW}$** hole-mean ($19.80\,\mathrm{K/mW}$ center) without circularity. Crucially, $\eta_{\mathrm{deliv}}$ **cancels identically** in the paired pulse-width ratio $R$ ($R_{\mathrm{mean}} = 0.7669$ for both CW-fitted and unfitted $\eta_{\mathrm{deliv}} = 1.0$, span $= 0.0$!).
3. **Verified 2-Field PDE Pulsed Temperatures (`results/summary_temperatures.json`, $P_{\mathrm{nom}} = 9.2\,\mathrm{mW}, T_0 = 298.0\,\mathrm{K}$):**
   - **Case 1 ($\mathrm{WSe}_x/\text{Graphene}, 10\,\mathrm{ms}$):** Hole-mean $T = \mathbf{398.1\,\mathrm{K}}$ ($[329.7, 468.9]\,\mathrm{K}$ CW-consistent; $679.7\,\mathrm{K}$ unfitted), hole-center $T = \mathbf{400.8\,\mathrm{K}}$, center-to-rim drop **only $5.5\,\mathrm{K}$** due to graphene's $20\times$ higher sheet conductance. Matches **Regime I** ($\sim 160\,^\circ\mathrm{C} = 433\,\mathrm{K}$ on MEMS E-chip, SI Fig. S11b), where Movie S1 shows vertically aligned $\mathrm{WSe}_{2+x}$ $(002)$ fringes ($d_{002} = 0.668 \pm 0.022\,\mathrm{nm}$ real-space, $7.95\%$ area fraction).
   - **Case 2 ($\mathrm{WSe}_x/\mathrm{MoSe_2}, 10\,\mathrm{ms}$):** Hole-mean $T = \mathbf{541.8\,\mathrm{K}}$ ($[382.3, 711.9]\,\mathrm{K}$; $1227.6\,\mathrm{K}$ unfitted), hole-center $T = \mathbf{622.0\,\mathrm{K}}$ ($[411.3, 876.9]\,\mathrm{K}$), crossing the **$300\,^\circ\mathrm{C}$ ($573\,\mathrm{K}$) Regime II threshold** (SI Fig. S11c) — explaining why Movie S2 suppresses vertical $(002)$ ribbons $13.7\times$ ($0.58\%$) and directly nucleates planar 2D $\mathrm{WSe_2}$ nanodomains!
   - **Case 3 ($\mathrm{WSe}_x/\mathrm{MoSe_2}, 300\,\mu\mathrm{s}$):** Hole-mean $T = \mathbf{485.0\,\mathrm{K}}$ ($[368.6, 632.9]\,\mathrm{K}$; $1011.0\,\mathrm{K}$ unfitted), hole-center $T = \mathbf{565.1\,\mathrm{K}}$ ($[397.6, 819.7]\,\mathrm{K}$), with **center-to-edge drop $\Delta T(0) - \Delta T(r_h) = 158.1\,\mathrm{K}$** ($[57.5, 386.0]\,\mathrm{K}$ in 1D radial; $159.1\,\mathrm{K}$ in 2D homogenized elliptical with $2.11\,\mathrm{K}$ rim anisotropy; $157.1\,\mathrm{K}$ in 2D explicit periodic hole array with $1.89\,\mathrm{K}$ rim anisotropy), unchanged from $10\,\mathrm{ms}$ ($158.1\,\mathrm{K}$) because $\tau_{\mathrm{hole}} = 43.1\,\mathrm{ns} \ll 300\,\mu\mathrm{s}$.
