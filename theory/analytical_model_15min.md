# Parameter-Independent Analytical Theory of Pulsed Laser Heating in a TEM

**Challenge 2.9 — Microscopy Hackathon 3:** *How does pulse width change laser heating in a TEM?*  
**Author:** Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India  
**Unit Convention:** SI units ($\mathrm{m, s, W, J, K}$) in all governing equations; laboratory display units ($\mu\mathrm{m}, \mathrm{nm}, \mathrm{ms}, \mu\mathrm{s}, \mathrm{mW}, \mathrm{K}$) clearly labeled in tables and text.

---

## 1. First Physical Model: Single-Mode Lumped Linear Thermal Relaxation

Consider a laser-heated specimen region (e.g., an amorphous $\mathrm{WSe}_x$ precursor film supported on a suspended 2D monolayer over a circular TEM membrane aperture) characterized by an effective lumped heat capacity $C > 0$ $[\mathrm{J\,K^{-1}}]$ and an effective linear thermal conductance $G > 0$ $[\mathrm{W\,K^{-1}}]$ (equivalent steady-state thermal resistance $R_{\mathrm{th}} \equiv 1/G$ $[\mathrm{K\,W^{-1}}]$) coupling the active zone to a heat sink maintained at initial/mount temperature $T_0$ ($T_0 = 298.0\,\mathrm{K}$ for room-temperature pulsed exposures).

### 1.1 Governing Energy-Balance ODE and Relaxation Timescale
Let $\Delta T(t) \equiv T(t) - T_0$ denote the temperature rise above the heat-sink temperature, and let $P_{\mathrm{abs}}(t)$ $[\mathrm{W}]$ denote the net optical power absorbed within the active control volume. Conservation of energy requires:

$$C \frac{d(\Delta T)}{dt} = P_{\mathrm{abs}}(t) - G\,\Delta T(t), \qquad \Delta T(0) = 0.$$

Dividing through by $G$ defines the unique intrinsic thermal relaxation timescale $\tau$ $[\mathrm{s}]$:

$$\tau \equiv \frac{C}{G} = R_{\mathrm{th}}\,C, \qquad \tau \frac{d(\Delta T)}{dt} + \Delta T(t) = \frac{P_{\mathrm{abs}}(t)}{G}.$$

### 1.2 Exact Rectangular-Pulse Heating and Cooling Solutions
For a single rectangular laser pulse of duration $t_p > 0$ and constant pulse-on absorbed power $P_{\mathrm{abs}} \ge 0$,

$$P_{\mathrm{abs}}(t) = \begin{cases} P_{\mathrm{abs}}, & 0 \le t \le t_p, \\ 0, & t > t_p. \end{cases}$$

1. **Heating Phase ($0 \le t \le t_p$):** Multiplying the ODE by the integrating factor $e^{t/\tau}$ and integrating from $0$ to $t$ with $\Delta T(0) = 0$:

   $$\frac{d}{dt}\!\left[\Delta T(t)\,e^{t/\tau}\right] = \frac{P_{\mathrm{abs}}}{G\,\tau}e^{t/\tau} = \frac{P_{\mathrm{abs}}}{C}e^{t/\tau} \implies \Delta T(t) = \frac{P_{\mathrm{abs}}}{G}\left(1 - e^{-t/\tau}\right), \qquad 0 \le t \le t_p.$$

   Because $\frac{d(\Delta T)}{dt} = \frac{P_{\mathrm{abs}}}{C}e^{-t/\tau} > 0$ for $P_{\mathrm{abs}} > 0$, $\Delta T(t)$ increases strictly monotonically throughout the laser pulse and attains its global maximum at the pulse termination $t = t_p$:

   $$\Delta T_{\mathrm{peak}}(t_p) \equiv \Delta T(t_p) = \frac{P_{\mathrm{abs}}}{G}\left(1 - e^{-t_p/\tau}\right).$$

2. **Cooling Phase ($t > t_p$):** For $t > t_p$, $P_{\mathrm{abs}}(t) = 0$, so $C \frac{d(\Delta T)}{dt} = -G\,\Delta T(t)$ subject to continuity at $t = t_p$:

   $$\Delta T(t) = \Delta T(t_p)\,e^{-(t - t_p)/\tau} = \frac{P_{\mathrm{abs}}}{G}\left(1 - e^{-t_p/\tau}\right)e^{-(t - t_p)/\tau}, \qquad t > t_p.$$

### 1.3 Exact Limiting and Conservation Checks
Every analytical and numerical solver must satisfy four exact identities:

1. **Zero-Power Identity ($P_{\mathrm{abs}} = 0$):** Setting $P_{\mathrm{abs}} = 0$ yields $\Delta T(t) \equiv 0$, i.e., $T(t) \equiv T_0 = 298.0\,\mathrm{K}$ identically for all $t \ge 0$.
2. **Short-Time Adiabatic Heating Slope ($t \ll \tau$):** Expanding $1 - e^{-t/\tau} = \frac{t}{\tau} - \frac{1}{2}\left(\frac{t}{\tau}\right)^2 + \mathcal{O}\!\left((t/\tau)^3\right)$ yields

   $$\Delta T(t) = \frac{P_{\mathrm{abs}}}{G}\cdot\frac{t}{C/G} + \mathcal{O}(t^2) = \frac{P_{\mathrm{abs}}}{C}\,t + \mathcal{O}(t^2), \qquad \left.\frac{d(\Delta T)}{dt}\right|_{t=0^+} = \frac{P_{\mathrm{abs}}}{C}.$$

   At $t = 0^+$, $\Delta T = 0$ so conductive loss $G\Delta T$ vanishes; all absorbed power goes into internal thermal storage, making the initial slope dependent **solely on $C$** and independent of $G$.
3. **Long-Pulse Continuous-Wave Steady State ($t_p \gg \tau$):** Taking $t_p/\tau \to \infty$ gives $e^{-t_p/\tau} \to 0$ and

   $$\Delta T_{\mathrm{ss}} = \lim_{t_p \to \infty} \Delta T(t_p) = \frac{P_{\mathrm{abs}}}{G} = P_{\mathrm{abs}} R_{\mathrm{th}},$$

   which depends **solely on $G$** and is completely independent of $C$.
4. **Global Energy Conservation:** Integrating the ODE over $t \in [0, \infty)$ gives

   $$G \int_0^\infty \Delta T(t)\,dt = \frac{P_{\mathrm{abs}}}{G}\cdot G \left[\int_0^{t_p}\!\left(1 - e^{-t/\tau}\right)dt + \left(1 - e^{-t_p/\tau}\right)\int_{t_p}^\infty e^{-(t-t_p)/\tau}dt\right] = P_{\mathrm{abs}}\Big[t_p - \tau(1 - e^{-t_p/\tau}) + \tau(1 - e^{-t_p/\tau})\Big] = P_{\mathrm{abs}}\,t_p = E_{\mathrm{abs}}.$$

   Thus total heat conducted to the sink over the full heating-plus-cooling cycle equals the absorbed pulse energy $E_{\mathrm{abs}} = P_{\mathrm{abs}} t_p$ identically for all $\tau > 0$.

---

## 2. End-of-Pulse Temperature-Rise Ratio for $\mathrm{MoSe_2}$ ($300\,\mu\mathrm{s}$ vs. $10\,\mathrm{ms}$)

Comparing Case 3 ($t_1 = 300\,\mu\mathrm{s} = 3.0\times 10^{-4}\,\mathrm{s}$) against Case 2 ($t_2 = 10\,\mathrm{ms} = 1.0\times 10^{-2}\,\mathrm{s}$) on the **identical** $\mathrm{WSe}_x/\mathrm{MoSe_2}$ specimen at identical pulse-on laser power ($P_{\mathrm{nom}} = 9.2\,\mathrm{mW}$, changing *only* pulse width by a factor $t_2/t_1 = 100/3 \approx 33.333$, i.e., $t_1/t_2 = 0.03$), the unknown absorbed power $P_{\mathrm{abs}}$ and steady-state conductance $G$ cancel algebraically in the end-of-pulse temperature-rise ratio:

$$R(\tau) \equiv \frac{\Delta T(t_1)}{\Delta T(t_2)} = \frac{1 - \exp(-t_1/\tau)}{1 - \exp(-t_2/\tau)} = \frac{1 - \exp(-0.0003/\tau)}{1 - \exp(-0.010/\tau)} \qquad (\tau \text{ in seconds}).$$

### 2.1 Proof of Strict Monotonicity and Asymptotic Regimes
Let $x \equiv t_1/\tau > 0$ and $k \equiv t_2/t_1 = 100/3 > 1$, so $R(\tau) = f(x) \equiv \frac{1 - e^{-x}}{1 - e^{-kx}}$. Differentiating $\ln f(x)$ for $x > 0$:

$$\frac{d}{dx}\ln f(x) = \frac{e^{-x}}{1 - e^{-x}} - \frac{k e^{-kx}}{1 - e^{-kx}} = \frac{1}{e^x - 1} - \frac{k}{e^{kx} - 1}.$$

Because $h(u) = e^u - 1$ is strictly convex on $u > 0$ with $h(0) = 0$, the secant slope $h(u)/u = (e^u - 1)/u$ increases strictly with $u$. For $k > 1$, $kx > x > 0$, hence $\frac{e^{kx} - 1}{kx} > \frac{e^x - 1}{x} \implies \frac{1}{e^x - 1} > \frac{k}{e^{kx} - 1} \implies f'(x) > 0$. By the chain rule,

$$\frac{dR(\tau)}{d\tau} = -\frac{t_1}{\tau^2}\,f'\!\left(\frac{t_1}{\tau}\right) < 0 \qquad \forall \tau \in (0, \infty).$$

Consequently, $R(\tau)$ is a **strictly decreasing $C^\infty$ bijection** mapping $\tau \in (0, \infty)$ onto $R \in (t_1/t_2,\, 1) = (0.03,\, 1)$:

1. **Fast-Relaxation / Quasi-Steady Limit ($\tau \ll 300\,\mu\mathrm{s}$):** Both $e^{-0.0003/\tau} \ll 1$ and $e^{-0.010/\tau} \ll e^{-0.0003/\tau} \ll 1$, giving
   $$R(\tau) = 1 - e^{-0.0003/\tau} + \mathcal{O}\!\left(e^{-0.010/\tau}\right) \longrightarrow 1 \quad (\tau \to 0^+).$$
   Steady state $\Delta T_{\mathrm{ss}} = P_{\mathrm{abs}}/G$ is reached well before $300\,\mu\mathrm{s}$; shortening the pulse from $10\,\mathrm{ms}$ to $300\,\mu\mathrm{s}$ produces **negligible reduction in peak temperature** (e.g., for $\tau \le 30\,\mu\mathrm{s}$, $1 - R(\tau) < 4.54\times 10^{-5}$, less than $0.005\%$).
2. **Intermediate Crossover Regime ($65\,\mu\mathrm{s} \lesssim \tau \lesssim 10\,\mathrm{ms}$):** The $10\,\mathrm{ms}$ pulse approaches or reaches steady state while the $300\,\mu\mathrm{s}$ pulse is truncated mid-ramp. Whenever $\tau \lesssim 1.0\,\mathrm{ms}$, $e^{-0.010/\tau} < 4.6\times 10^{-5}$, yielding the closed-form analytical inversion for fractional peak reduction $\delta \equiv 1 - R(\tau)$:
   $$\tau_\delta \approx \frac{t_1}{\ln(1/\delta)} = \frac{300\,\mu\mathrm{s}}{-\ln\delta} \qquad (\text{relative error } < 10^{-4} \text{ for all } \delta \le 0.75).$$
3. **Slow-Relaxation / Adiabatic-Integration Limit ($\tau \gg 10\,\mathrm{ms}$):** Both pulses terminate during the linear adiabatic ramp $\Delta T(t_p) \approx (P_{\mathrm{abs}}/C)\,t_p$:
   $$R(\tau) = \frac{t_1}{t_2}\left[1 + \frac{t_2 - t_1}{2\tau} + \mathcal{O}\!\left(\frac{t_2^2}{\tau^2}\right)\right] \longrightarrow \frac{t_1}{t_2} = 0.03 \quad (\tau \to \infty).$$
   Thus, for any single-mode passive system (and, as proved in Section 3, any collocated multi-mode passive linear system), **peak temperature rise cannot fall below $3\%$ of the $10\,\mathrm{ms}$ value** (maximum reduction $97\%$).

### 2.2 Exact $\tau$ Thresholds Required for Fractional Peak-Temperature Reduction
Solving $R(\tau_\delta) = 1 - \delta$ numerically to machine precision ($10^{-15}$ relative tolerance) yields Table 1.

**Table 1. Exact Thermal Relaxation Timescale Thresholds $\tau_\delta$ for Peak $\Delta T$ Reduction ($300\,\mu\mathrm{s}$ vs. $10\,\mathrm{ms}$)**

| Peak $\Delta T$ Reduction $\delta = 1 - R$ | Target Ratio $R(\tau_\delta)$ | Exact $\tau_\delta$ ($\mathrm{s}$) | Exact $\tau_\delta$ ($\mu\mathrm{s}$) | Exact $\tau_\delta$ ($\mathrm{ms}$) | Closed-Form $-t_1/\ln\delta$ ($\mu\mathrm{s}$) | Pulse-On Dose Ratio $I_{\mathrm{on}}(300\,\mu\mathrm{s})/I_{\mathrm{on}}(10\,\mathrm{ms})$ |
|---:|---:|---:|---:|---:|---:|---:|
| $1\%$ | $0.9900$ | $6.514417\times 10^{-5}$ | $65.144$ | $0.0651$ | $65.144$ | $0.02371$ |
| $5\%$ | $0.9500$ | $1.001425\times 10^{-4}$ | $100.142$ | $0.1001$ | $100.142$ | $0.02069$ |
| $10\%$ | $0.9000$ | $1.302883\times 10^{-4}$ | $130.288$ | $0.1303$ | $130.288$ | $0.01852$ |
| $25\%$ | $0.7500$ | $2.164043\times 10^{-4}$ | $216.404$ | $0.2164$ | $216.404$ | $0.01407$ |
| $50\%$ | $0.5000$ | $4.328085\times 10^{-4}$ | $432.809$ | $0.4328$ | $432.809$ | $0.00874$ |
| $75\%$ | $0.2500$ | $1.042901\times 10^{-3}$ | $1042.901$ | $1.0429$ | $1042.818$ | $0.00439$ |
| $90\%$ | $0.1000$ | $2.952436\times 10^{-3}$ | $2952.436$ | $2.9524$ | $2847.366$ | $0.00206$ |
| $95\%$ | $0.0500$ | $8.552167\times 10^{-3}$ | $8552.167$ | $8.5522$ | $5848.718$ | $0.00127$ |

### 2.3 Peak Temperature Ratio vs. Integrated Thermal Budget (Time-at-Temperature)
A critical physical pitfall is conflating the **$33.3\times$ reduction in delivered pulse energy** ($E_{300\,\mu\mathrm{s}}/E_{10\,\mathrm{ms}} = t_1/t_2 = 0.03$) with an equivalent reduction in **peak temperature rise** $\Delta T_{\mathrm{peak}}$:

1. **Full-Cycle Linear Thermal Impulse:** By Section 1.3, $I_{\mathrm{tot}}(t_p) \equiv \int_0^\infty \Delta T(t)\,dt = \frac{P_{\mathrm{abs}} t_p}{G}$, so the ratio of total temperature-time areas is **identically** $I_{\mathrm{tot}}(t_1)/I_{\mathrm{tot}}(t_2) = t_1/t_2 = 0.03$ for *every* $\tau \in (0, \infty)$—even when $\tau = 1\,\mu\mathrm{s}$ and $R(\tau) = 1.000000$!
2. **Pulse-On Thermal Budget:** Integrating $\Delta T(t)$ strictly over the laser-on window $[0, t_p]$ yields
   $$I_{\mathrm{on}}(t_p) \equiv \int_0^{t_p} \Delta T(t)\,dt = \frac{P_{\mathrm{abs}}}{G}\left[t_p - \tau\left(1 - e^{-t_p/\tau}\right)\right] \implies \frac{I_{\mathrm{on}}(t_1)}{I_{\mathrm{on}}(t_2)} \in \left(\left(\frac{t_1}{t_2}\right)^2,\, \frac{t_1}{t_2}\right) = (0.0009,\, 0.03),$$
   which drops from $0.03$ in the fast limit ($\tau \ll t_1$) down to $(t_1/t_2)^2 = 9\times 10^{-4}$ ($1111\times$ reduction) in the slow adiabatic limit ($\tau \gg t_2$).
3. **Thermally Activated Crystallization / Desorption Kinetics (Arrhenius Dose):** Solid-state crystallization, grain coarsening, and selenium volatilization follow thermally activated rates $k(T) = k_0 \exp\!\left(-E_a / [k_B T(t)]\right)$, with integrated transformation progress governed by the Arrhenius thermal dose:
   $$\mathcal{D}_{\mathrm{Arr}}(t_p) \equiv \int_0^\infty k_0 \exp\!\left(-\frac{E_a}{k_B [T_0 + \Delta T(t)]}\right) dt.$$
   - **If $\tau \ll 300\,\mu\mathrm{s}$ ($R \approx 1$):** Both $300\,\mu\mathrm{s}$ and $10\,\mathrm{ms}$ pulses reach the **same peak temperature** $T_{\mathrm{peak}} = T_0 + P_{\mathrm{abs}}/G$, so instantaneous thermodynamic thresholds (e.g., local melting $T > T_m$) are crossed equally, **but** the high-temperature dwell duration shrinks by $33.3\times$ ($\mathcal{D}_{\mathrm{Arr}}(300\,\mu\mathrm{s})/\mathcal{D}_{\mathrm{Arr}}(10\,\mathrm{ms}) \approx 0.03$), strongly suppressing time-dependent coarsening, Ostwald ripening, and volatile $\mathrm{Se}$ loss per pulse.
   - **If $\tau \gtrsim 200\,\mu\mathrm{s}$ ($R \le 0.77$):** Shortening the pulse reduces *both* peak temperature $T_{\mathrm{peak}}$ and dwell time, causing $\mathcal{D}_{\mathrm{Arr}}(300\,\mu\mathrm{s})/\mathcal{D}_{\mathrm{Arr}}(10\,\mathrm{ms}) \ll 0.03$ via the exponential Boltzmann factor $\exp(-E_a/[k_B T_{\mathrm{peak}}])$, potentially quenching thermally activated crystallization altogether unless laser power is increased.

---

## 3. Generalization to Distributed Passive Linear Thermal Response

A real TEM specimen is not a single lumped node: heat diffuses radially across the $2.5\,\mu\mathrm{m}$ suspended $\mathrm{WSe}_x/\text{2D}$ aperture, crosses a van der Waals / $\mathrm{SiN_x}$ Kapitza interface, and spreads across a $200\,\mathrm{nm}$ thick porous $\mathrm{SiN_x}$ membrane window toward macroscopic grid bars. Under linear passive heat transport, the step response takes the multi-mode relaxation form:

$$\Delta T(t) = P \sum_{i=1}^{N} R_i \left(1 - e^{-t/\tau_i}\right) \quad \left(\text{or } P \int_0^\infty \left(1 - e^{-t/\tau}\right) d\mu(\tau)\right), \qquad 0 < \tau_1 < \tau_2 < \dots < \tau_N < \infty,$$

where $R_i$ $[\mathrm{K\,W^{-1}}]$ is the modal thermal resistance of eigenmode $i$ and $R_{\mathrm{CW}} = \sum_{i=1}^N R_i$ is the steady-state ($\mathrm{CW}$) resistance.

### 3.1 Convex Weighted-Combination Theorem
**Theorem 3.1 (Convexity of Multi-Mode Pulse Ratio).** *Assume $R_i \ge 0$ for all $i = 1, \dots, N$ with $\sum_{i=1}^N R_i > 0$. For any $0 < t_1 < t_2$, the multi-mode end-of-pulse temperature-rise ratio*

$$R_{\mathrm{multi}}(t_1, t_2) \equiv \frac{\Delta T(t_1)}{\Delta T(t_2)} = \frac{\sum_{i=1}^N R_i \left(1 - e^{-t_1/\tau_i}\right)}{\sum_{j=1}^N R_j \left(1 - e^{-t_2/\tau_j}\right)}$$

*is an exact convex combination of the single-mode ratios $R_{\mathrm{single}}(\tau_i; t_1, t_2) \equiv \frac{1 - e^{-t_1/\tau_i}}{1 - e^{-t_2/\tau_i}}$:*

$$R_{\mathrm{multi}}(t_1, t_2) = \sum_{i=1}^N w_i(t_2)\,R_{\mathrm{single}}(\tau_i; t_1, t_2), \qquad w_i(t_2) \equiv \frac{R_i \left(1 - e^{-t_2/\tau_i}\right)}{\sum_{j=1}^N R_j \left(1 - e^{-t_2/\tau_j}\right)} \ge 0, \qquad \sum_{i=1}^N w_i(t_2) = 1.$$

*Proof.* Since $t_2 > 0$ and $\tau_i > 0$, $1 - e^{-t_2/\tau_i} > 0$ strictly for every $i$. Multiplying and dividing each numerator term by $(1 - e^{-t_2/\tau_i})$ gives $R_i(1 - e^{-t_1/\tau_i}) = \big[R_i(1 - e^{-t_2/\tau_i})\big] R_{\mathrm{single}}(\tau_i; t_1, t_2)$. Because $R_i \ge 0$ and at least one $R_i > 0$, the denominator $\sum_j R_j(1 - e^{-t_2/\tau_j}) > 0$, yielding $w_i(t_2) \ge 0$ and $\sum_{i=1}^N w_i(t_2) = 1$. $\blacksquare$

**Physical Interpretation of $w_i(t_2)$:** The weight $w_i(t_2)$ is **not** the raw DC resistance fraction $f_i \equiv R_i / R_{\mathrm{CW}}$; rather, $w_i(t_2)$ is the fraction of the *long-pulse ($t_2 = 10\,\mathrm{ms}$) temperature rise* contributed by mode $i$. Any ultra-slow mode with $\tau_i \gg t_2$ is automatically suppressed in $w_i(t_2)$ by the factor $(1 - e^{-t_2/\tau_i}) \approx t_2/\tau_i \ll 1$.

### 3.2 Rigorous Upper and Lower Bounds Under Stated Assumptions
From Theorem 3.1 and strict decreasing monotonicity of $R_{\mathrm{single}}(\tau; t_1, t_2)$:

1. **Universal Passive Positivity Bound ($R_i \ge 0$, $0 < \tau_i < \infty$):**
   $$\frac{t_1}{t_2} < R_{\mathrm{multi}}(t_1, t_2) < 1 \qquad \Big(0.03 < R_{\mathrm{multi}}(300\,\mu\mathrm{s}, 10\,\mathrm{ms}) < 1\Big).$$
2. **Bounded Spectral Support ($\tau_{\min} \le \tau_i \le \tau_{\max}$, $R_i \ge 0$):**
   $$R_{\mathrm{single}}(\tau_{\max}; t_1, t_2) \le R_{\mathrm{multi}}(t_1, t_2) \le R_{\mathrm{single}}(\tau_{\min}; t_1, t_2),$$
   with both bounds sharp (attained by single-mode distributions at $\tau_{\max}$ and $\tau_{\min}$).
3. **Two-Band Fast/Slow Resistance Partition ($f_{\mathrm{fast}} + f_{\mathrm{slow}} = 1$) and Non-Monotonic Slow-Mode Theorem:**
   Suppose steady-state resistance partitions into fast local hole modes ($\tau_i \le \tau_{f,\max} \ll t_1$) carrying DC resistance fraction $f_{\mathrm{fast}} \in (0, 1)$ and slower support-spreading modes ($\tau_j \ge \tau_{s,\min}$) carrying $f_{\mathrm{slow}} = 1 - f_{\mathrm{fast}}$. Writing $\alpha_f \equiv 1 - e^{-t_1/\tau_{f,\max}} \approx 1$:
   - **Universal lower bound independent of slow-mode timescales:** Since $1 - e^{-t_1/\tau_j} > 0$ and $1 - e^{-t_2/\tau_j} < 1$,
     $$R_{\mathrm{multi}}(t_1, t_2) > \frac{f_{\mathrm{fast}}\,\alpha_f}{f_{\mathrm{fast}} + f_{\mathrm{slow}}} = f_{\mathrm{fast}}\,\alpha_f \approx f_{\mathrm{fast}}.$$
   - **Exact worst-case slow timescale $\tau_s^*(f_{\mathrm{fast}})$:** Crucially, for fixed $f_{\mathrm{fast}} > 0$, $R_{2\text{-band}}(\tau_s) = \frac{f_{\mathrm{fast}} + f_{\mathrm{slow}}(1 - e^{-t_1/\tau_s})}{f_{\mathrm{fast}} + f_{\mathrm{slow}}(1 - e^{-t_2/\tau_s})}$ is **non-monotonic** in $\tau_s$: it approaches $1$ both as $\tau_s \to 0^+$ (slow mode equilibrates within $300\,\mu\mathrm{s}$) **and** as $\tau_s \to \infty$ (ultra-slow mode remains frozen out during *both* $300\,\mu\mathrm{s}$ and $10\,\mathrm{ms}$, so $w_{\mathrm{slow}}(t_2) \to 0$!). It achieves a unique global minimum at an intermediate timescale $\tau_s^* \in (2.8\,\mathrm{ms},\, 5.6\,\mathrm{ms})$ between $t_1$ and $t_2$:
     - For $f_{\mathrm{fast}} = 0.90, f_{\mathrm{slow}} = 0.10$: global minimum $R_{\min} = 0.9127$ at $\tau_s^* = 2.840\,\mathrm{ms}$.
     - For $f_{\mathrm{fast}} = 0.75, f_{\mathrm{slow}} = 0.25$: global minimum $R_{\min} = 0.7808$ at $\tau_s^* = 2.976\,\mathrm{ms}$.
     - For $f_{\mathrm{fast}} = 0.50, f_{\mathrm{slow}} = 0.50$: global minimum $R_{\min} = 0.5569$ at $\tau_s^* = 3.321\,\mathrm{ms}$.

### 3.3 PDE Self-Adjointness Proof: When $R_i \ge 0$ Holds vs. When $R_i < 0$ or Nonlinearity Occurs
Consider the linear passive inhomogeneous heat equation on a bounded domain $\Omega \subset \mathbb{R}^d$ ($u(\mathbf{x}, t) \equiv T(\mathbf{x}, t) - T_0$):

$$c(\mathbf{x})\frac{\partial u}{\partial t} = \nabla\cdot\!\big(\kappa(\mathbf{x})\nabla u\big) - \gamma(\mathbf{x})u + P(t)\,\phi_{\mathrm{src}}(\mathbf{x}), \qquad u(\mathbf{x}, 0) = 0,$$

with $c(\mathbf{x}) > 0$, symmetric positive-definite conductivity tensor $\kappa(\mathbf{x}) \succ 0$, volumetric/surface linearized loss $\gamma(\mathbf{x}) \ge 0$, source profile $\phi_{\mathrm{src}}(\mathbf{x}) \ge 0$, and homogeneous passive boundary conditions ($u|_{\Gamma_D} = 0$, $(\kappa\nabla u)\cdot\mathbf{n}|_{\Gamma_N} = 0$, $[(\kappa\nabla u)\cdot\mathbf{n} + h_b u]|_{\Gamma_R} = 0$ with $h_b \ge 0$, and at least one active sink via $\Gamma_D \neq \emptyset$, $\gamma > 0$, or $h_b > 0$).

1. **Spectral Decomposition via Self-Adjointness:** On the weighted Hilbert space $\mathcal{H} = L^2(\Omega; c(\mathbf{x})\,d\mathbf{x})$ with inner product $\langle f, g\rangle_c = \int_\Omega f(\mathbf{x})g(\mathbf{x})c(\mathbf{x})\,d\mathbf{x}$, Green's first identity yields for the operator $\mathcal{L}u \equiv -\frac{1}{c}[\nabla\cdot(\kappa\nabla u) - \gamma u]$:
   $$\langle \mathcal{L}u, v\rangle_c = \int_\Omega (\nabla u)^\top \kappa(\mathbf{x})\nabla v\,d\mathbf{x} + \int_\Omega \gamma u v\,d\mathbf{x} + \int_{\Gamma_R} h_b u v\,dS = \langle u, \mathcal{L}v\rangle_c.$$
   Hence $\mathcal{L}$ is **self-adjoint and strictly positive-definite** on $\mathcal{H}$, admitting a complete $c$-orthonormal eigenbasis $\{\psi_i(\mathbf{x})\}_{i=1}^\infty$ with real eigenvalues $0 < \lambda_1 \le \lambda_2 \le \dots \to \infty$ ($\tau_i = 1/\lambda_i > 0$). Projecting a step input $P(t) = P\,\mathbf{1}_{t \ge 0}$ onto $\psi_i$ and evaluating any linear temperature-observation functional $\Delta T_{\mathrm{obs}}(t) = \int_\Omega \phi_{\mathrm{obs}}(\mathbf{x})u(\mathbf{x}, t)\,d\mathbf{x}$ gives:
   $$\Delta T_{\mathrm{obs}}(t) = P \sum_{i=1}^\infty R_i\left(1 - e^{-t/\tau_i}\right), \qquad R_i = \tau_i\,s_i\,o_i, \qquad s_i \equiv \int_\Omega \phi_{\mathrm{src}}\psi_i\,d\mathbf{x}, \quad o_i \equiv \int_\Omega \phi_{\mathrm{obs}}\psi_i\,d\mathbf{x}.$$

2. **Strict Non-Negativity ($R_i \ge 0$) for Collocated Source and Sensor:** Whenever the observation weight is proportional to the spatial absorption distribution, $\phi_{\mathrm{obs}}(\mathbf{x}) = \beta\,\phi_{\mathrm{src}}(\mathbf{x})$ ($\beta > 0$)—such as laser-beam-weighted optical thermometry (Raman/PL/reflectance probed by the heating beam), uniform disk heating with disk-averaged observation, or a collocated point source and point thermometer $\phi_{\mathrm{src}} = \phi_{\mathrm{obs}} = \delta_\epsilon(\mathbf{x} - \mathbf{x}_0)$—we have $o_i = \beta s_i$, proving
   $$R_i = \beta\,\tau_i\,s_i^2 \ge 0 \qquad \forall i \ge 1.$$
   (Even when $\phi_{\mathrm{obs}}$ is the hole center $\delta_\epsilon(\mathbf{x})$ while $\phi_{\mathrm{src}}$ is a centered symmetric Gaussian of width $\gtrsim r_{\mathrm{hole}}$, local initial heating $d\Delta T_{\mathrm{obs}}/dt|_{0^+} > 0$ keeps the dominant radial modes strictly positive; in a 2-node hole+support network, $R_{\mathrm{fast}} > 0$ and $R_{\mathrm{slow}} > 0$ hold strictly whenever the initial adiabatic heating rate of the suspended hole exceeds that of the thick $\mathrm{SiN_x}$ support, $P_1/C_1 > P_2/C_2$.)

3. **Signed Modal Weights ($R_i < 0$) for Non-Collocated / Remote Observation:** Suppose the thermometer is disjoint from the heated zone: $\mathrm{supp}(\phi_{\mathrm{src}}) \cap \mathrm{supp}(\phi_{\mathrm{obs}}) = \emptyset$. Directly from the PDE at $t = 0^+$,
   $$\left.\frac{d(\Delta T_{\mathrm{obs}})}{dt}\right|_{t=0^+} = P \int_\Omega \frac{\phi_{\mathrm{obs}}(\mathbf{x})\phi_{\mathrm{src}}(\mathbf{x})}{c(\mathbf{x})}\,d\mathbf{x} = 0 \implies \sum_{i=1}^\infty \frac{R_i}{\tau_i} = 0.$$
   Because the elliptic maximum principle forces steady-state positivity $R_{\mathrm{CW}} = \sum_{i=1}^\infty R_i > 0$, at least one slow mode satisfies $R_m > 0$; thus $\sum_i R_i/\tau_i = 0$ **strictly requires at least one fast mode to have $R_k < 0$**. Physically, negative fast-mode weights cancel the initial linear slope to create an S-shaped diffusive propagation lag ($\Delta T_{\mathrm{obs}}(t) \sim \operatorname{erfc}(L/\sqrt{4Dt})$), allowing non-collocated pulse ratios $\Delta T_{\mathrm{obs}}(t_1)/\Delta T_{\mathrm{obs}}(t_2)$ to drop **below** $t_1/t_2 = 0.03$.

4. **Physical Nonlinearities Breaking Linear Superposition:**
   - **Temperature-dependent conductivity $\kappa(T)$:** Phonon Umklapp scattering in crystalline 2D $\mathrm{MoSe_2}$ and graphene causes $\kappa(T) \propto T^{-\alpha}$ ($\alpha \approx 0.5\text{--}1.2$) above $300\,\mathrm{K}$ (whereas amorphous $\mathrm{WSe}_x$ and $\mathrm{SiN_x}$ exhibit weak glass-like positive or flat $d\kappa/dT$). Falling $\kappa(T)$ increases differential resistance $d\Delta T_{\mathrm{ss}}/dP$ at high power and lengthens instantaneous $\tau(T)$.
   - **Temperature-dependent heat capacity $c_p(T)$:** Rising $c_p(T)$ between $77\,\mathrm{K}$ and the Dulong-Petit plateau ($\sim 500\text{--}800\,\mathrm{K}$) reduces initial $dT/dt = P_{\mathrm{abs}}/C(T)$ at higher $T$.
   - **Nonlinear thermal radiation:** $P_{\mathrm{rad}} = 2 A \varepsilon_{\mathrm{tot}} \sigma_{\mathrm{SB}} (T^4 - T_0^4)$ introduces quartic damping at extreme temperatures ($T \gtrsim 1200\,\mathrm{K}$), shortening effective relaxation time.
   - **Phase-change enthalpy & volatilization:** Exothermic amorphous-to-crystalline relaxation and endothermic excess-$\mathrm{Se}$ sublimation transiently perturb $dT/dt$.
   - **Irreversible optical absorptance evolution $\alpha(t)$:** Crystallization of amorphous $\mathrm{WSe}_x$ into $2\mathrm{H}\text{-}\mathrm{WSe_2}$ near the $785\,\mathrm{nm}$ ($1.58\,\mathrm{eV}$) exciton/band-edge modifies $\alpha$ across successive pulses, breaking time-invariance across a staircase pulse train.

---

## 4. Limits of CW Calibration: Non-Uniqueness Theorem and Explicit 1-Mode vs. 2-Mode Construction

### 4.1 CW Non-Uniqueness Theorem
**Theorem 4.1 (Non-Uniqueness of Transient Heating from CW Calibration).** *A continuous-wave ($\mathrm{CW}$) steady-state calibration determines solely the zero-frequency thermal resistance $R_{\mathrm{CW}} \equiv \lim_{t\to\infty} \Delta T(t)/P_{\mathrm{abs}} = \sum_{i=1}^N R_i$. For any fixed $R_{\mathrm{CW}} > 0$ and any fixed pulse pair $0 < t_1 < t_2$, the set of collocated passive linear thermal models ($R_i \ge 0, \tau_i > 0$) matching $\Delta T_{\mathrm{CW}}/P_{\mathrm{abs}} = R_{\mathrm{CW}}$ exactly spans the entire open interval of transient ratios:*

$$\left\{ \frac{\Delta T(t_1)}{\Delta T(t_2)} \;:\; R_i \ge 0,\; \sum_{i=1}^N R_i = R_{\mathrm{CW}},\; \tau_i > 0 \right\} = \left(\frac{t_1}{t_2},\, 1\right) = (0.03,\, 1).$$

*Proof.* For $N = 1$ with $R_1 = R_{\mathrm{CW}}$, $C_1 = \tau_1 / R_{\mathrm{CW}}$ is unconstrained by $R_{\mathrm{CW}}$; varying $C_1 \in (0, \infty)$ sweeps $\tau_1 \in (0, \infty)$, and by Section 2.1, $R_{\mathrm{single}}(\tau_1; t_1, t_2)$ continuously maps $(0, \infty)$ onto $(t_1/t_2, 1)$. By Theorem 3.1, no $N$-mode collocated passive model can exit $(t_1/t_2, 1)$. $\blacksquare$

**Implication for Challenge 2.9:** Measuring a $\mathrm{CW}$ EELS temperature-vs-power slope (such as $\sim 17\,\mathrm{K/mW}$ on bare suspended $\mathrm{MoSe_2}$ at $77\,\mathrm{K}$) fixes $P_{\mathrm{abs}}/G = (\alpha\eta_{\mathrm{beam}}) R_{\mathrm{CW}}$ for that reference configuration, **but places zero constraint on $\tau$ or $R(300\,\mu\mathrm{s}, 10\,\mathrm{ms})$** without an independent physical determination of heat capacities $C_i$ and support-spreading geometry.

### 4.2 Explicit Physically Motivated 1-Mode vs. 2-Mode Construction
Consider the coupled two-node representation of the TEM membrane architecture:
- **Node 1 (Suspended $2.5\,\mu\mathrm{m}$ aperture: $\mathrm{WSe}_x$ + monolayer):** small heat capacity $C_1$, absorbs $P_1 = \eta_1 P$, coupled to the $\mathrm{SiN_x}$ rim via conductance $G_{12} = 1/R_{12}$.
- **Node 2 (Surrounding $200\,\mathrm{nm}$ holey $\mathrm{SiN_x}$ support window):** much larger heat capacity $C_2 \gg C_1$, absorbs $P_2 = \eta_2 P = \xi P_1$ across the beam skirt, coupled to the silicon chip / TEM grid bars via conductance $G_2 = 1/R_2$.

The coupled energy-balance equations

$$C_1 \frac{d(\Delta T_1)}{dt} = P_1 - G_{12}(\Delta T_1 - \Delta T_2), \qquad C_2 \frac{d(\Delta T_2)}{dt} = \xi P_1 + G_{12}(\Delta T_1 - \Delta T_2) - G_2 \Delta T_2$$

have exact $\mathrm{CW}$ hole resistance $R_{\mathrm{CW}} \equiv \Delta T_{1,\mathrm{ss}}/P_1 = R_{12} + (1 + \xi)R_2$ and exact closed-form eigenmode decay rates

$$\lambda_{\pm} = \frac{1}{\tau_{\pm}} = \frac{1}{2}\left[\left(\frac{G_{12}}{C_1} + \frac{G_{12} + G_2}{C_2}\right) \pm \sqrt{\left(\frac{G_{12}}{C_1} - \frac{G_{12} + G_2}{C_2}\right)^2 + \frac{4 G_{12}^2}{C_1 C_2}}\right],$$

with modal resistances $R_{\mathrm{fast}} + R_{\mathrm{slow}} = R_{\mathrm{CW}}$ determined exactly by matching initial slope $\lambda_+ R_{\mathrm{fast}} + \lambda_- R_{\mathrm{slow}} = 1/C_1$:

$$R_{\mathrm{fast}} = \frac{1/C_1 - \lambda_- R_{\mathrm{CW}}}{\lambda_+ - \lambda_-}, \qquad R_{\mathrm{slow}} = R_{\mathrm{CW}} - R_{\mathrm{fast}}.$$

Table 2 compares four explicit passive models possessing **identical CW steady-state temperature rise** $\Delta T_{\mathrm{CW}}$ ($R_{\mathrm{CW}}$ normalized to unity, or equivalently scaled to any common $\mathrm{CW}$ slope $\Delta T_{\mathrm{CW}}/P_{\mathrm{nom}}$):

**Table 2. Explicit CW-Matched Models Sharing Identical Steady-State $\Delta T_{\mathrm{CW}}$ Yet Distinct $300\,\mu\mathrm{s}$ vs. $10\,\mathrm{ms}$ Transients**

| Model Architecture | Modal Timescales $(\tau_{\mathrm{fast}},\, \tau_{\mathrm{slow}})$ | Normalized Modal Shares $(R_{\mathrm{fast}}/R_{\mathrm{CW}},\, R_{\mathrm{slow}}/R_{\mathrm{CW}})$ | $\Delta T(300\,\mu\mathrm{s}) / \Delta T_{\mathrm{CW}}$ | $\Delta T(10\,\mathrm{ms}) / \Delta T_{\mathrm{CW}}$ | Pulse Ratio $R = \frac{\Delta T(300\,\mu\mathrm{s})}{\Delta T(10\,\mathrm{ms})}$ | Residual at $2.0\,\mathrm{s}$ ($0.5\,\mathrm{Hz}$ Staircase) |
|---|---|---|---|---:|---:|---:|
| **Model A:** Fast 1-Mode (Suspended hole dominated) | $\tau = 2.000\,\mu\mathrm{s}$ | $(1.0000,\, 0)$ | $1.0000$ | $1.0000$ | **$1.0000$** ($0.0\%$ drop) | $0$ ($< 10^{-300}$) |
| **Model B2:** 2-Node Membrane + Fast-Millisecond Support ($\xi = 2$) | $\tau_f = 2.249\,\mu\mathrm{s}$, $\tau_s = 1.000\,\mathrm{ms}$ | $(0.7492,\, 0.2508)$ | $0.8142$ | $1.0000$ | **$0.8142$** ($18.6\%$ drop) | $0$ ($< 10^{-300}$) |
| **Model B1:** 2-Node Equal Hole/Support Split ($\xi = 0$) | $\tau_f = 1.998\,\mu\mathrm{s}$, $\tau_s = 2.002\,\mathrm{ms}$ | $(0.4990,\, 0.5010)$ | $0.5687$ | $0.9966$ | **$0.5707$** ($42.9\%$ drop) | $0$ ($< 10^{-300}$) |
| **Model C:** Slow 1-Mode (Large thermal mass limit) | $\tau = 2.000\,\mathrm{ms}$ | $(0,\, 1.0000)$ | $0.1393$ | $0.9933$ | **$0.1402$** ($86.0\%$ drop) | $0$ ($< 10^{-300}$) |

Notice two decisive physical conclusions directly visible in Table 2:
1. Despite **identical CW calibration**, shortening the pulse from $10\,\mathrm{ms}$ to $300\,\mu\mathrm{s}$ leaves peak temperature completely unchanged in **Model A** ($R = 1.000$), lowers peak $\Delta T$ modestly by $18.6\%$ in **Model B2** ($R = 0.814$), cuts peak $\Delta T$ nearly in half in **Model B1** ($R = 0.571$), and suppresses peak $\Delta T$ by $86\%$ in **Model C** ($R = 0.140$).
2. Therefore, predicting where the physical $\mathrm{WSe}_x/\mathrm{MoSe_2}$ and $\mathrm{WSe}_x/\text{graphene}$ TEM membranes sit on the $(R_{\mathrm{fast}}/R_{\mathrm{CW}},\, \tau_{\mathrm{fast}},\, \tau_{\mathrm{slow}})$ manifold requires first-principles evaluation of the optical beam-hole overlap, thin-film areal heat capacities, lateral 2D vs. porous-$\mathrm{SiN_x}$ conductances, and interfacial Kapitza transport (derived quantitatively in Stage 2: `absorbed_power_and_geometry.md` and `material_properties_and_transport.md`).
