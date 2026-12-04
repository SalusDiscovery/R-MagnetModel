# Capillary Breakthrough Modeling Approach

This model estimates the number of paramagnetic beads and packed bead-packet volume required to push through a circular aqueous–oil interface (an open pore of diameter $D_{\text{pore}}$ in an infinitely thin, stiff membrane).

---

## 1. Young–Laplace Breakthrough Threshold

As magnetic beads accumulate at the flat interface ($z = 0$), they exert an axial magnetic pull force distributed across the circular pore area $A_{\text{pore}} = \pi R_{\text{pore}}^2$, where $R_{\text{pore}} = D_{\text{pore}} / 2$.

When the interface is flat, essentially zero capillary pressure opposes an initial deflection. As the interface bows toward the magnet, its curvature increases until it reaches a **hemisphere** ($R_{\text{curv}} = R_{\text{pore}}$), which is the point of maximum capillary restoring pressure:

$$\Delta P_{\max} = \frac{2\gamma}{R_{\text{pore}}}$$

Multiplying by the pore area gives the critical restoring force at the hemispherical point of no return:

$$F_{\text{cap,max}} = \Delta P_{\max} \, A_{\text{pore}} = 2\pi R_{\text{pore}}\gamma = \pi D_{\text{pore}}\gamma$$

Beyond the hemisphere, the radius of curvature grows again, the interface weakens, and the bead packet streams through and pinches off.

---

## 2. Oil–Water Interfacial Tension & Surfactant Model

Two alkane oil phases are modeled:
- **Hexadecane (25 °C):** pure water baseline $\gamma_0 = 53\text{ mN/m}$
- **Molten Paraffin Wax (68 °C):** pure water baseline $\gamma_0 = 47\text{ mN/m}$

Adding surfactant at bulk concentration $c$ (% w/v) lowers $\gamma$ according to the **Szyszkowski–Langmuir** equation (combining the Gibbs adsorption isotherm $d\gamma = -mRT\Gamma\,d\ln c$ with a Langmuir monolayer $\Gamma = \Gamma_{\max}\frac{K_{\text{ads}}c}{1 + K_{\text{ads}}c}$) up to the critical micelle concentration (CMC), above which the interface is saturated and $\gamma$ plateaus at $\gamma_{\text{cmc}}$:

$$\gamma(c) = \begin{cases}
\gamma_0 - (\gamma_0 - \gamma_{\text{cmc}}) \dfrac{\ln(1 + K_{\text{ads}} c)}{\ln(1 + K_{\text{ads}} \cdot \text{CMC})}, & c < \text{CMC} \\
\gamma_{\text{cmc}}, & c \ge \text{CMC}
\end{cases}$$

- **Ultra-dilute ($K_{\text{ads}} c \ll 1$):** $\ln(1 + K_{\text{ads}} c) \approx K_{\text{ads}} c$, so $\gamma$ decreases linearly with $c$.
- **Intermediate to near-CMC ($K_{\text{ads}} c \gg 1$):** $\gamma$ decreases logarithmically (linearly in $\ln c$) with slope $-mRT\Gamma_{\max}$ until reaching $\gamma_{\text{cmc}}$ at the CMC.
- **Surfactant-specific affinity:** The dimensionless product $K_{\text{ads}} \cdot \text{CMC}$ satisfies $\ln(1 + K_{\text{ads}} \cdot \text{CMC}) = \frac{\gamma_0 - \gamma_{\text{cmc}}}{mRT\Gamma_{\max}}$, where $\Gamma_{\max} = 1/(N_A A_{\min})$ depends on the headgroup footprint $A_{\min}$ and $m$ is the ionic factor ($m = 1$ for nonionics, $m \approx 1.5\text{--}2$ for ionics in low salt). Consequently, nonionic Tween-20 and Triton X-100 enter the logarithmic regime at a much smaller fraction of their CMC than anionic Sarkosyl.

Representative water–alkane parameters used in the app:

| Surfactant | Type | CMC (% w/v) | $K_{\text{ads}} \cdot \text{CMC}$ | $\gamma_{\text{cmc}}$ Hexadecane (25 °C) | $\gamma_{\text{cmc}}$ Paraffin (68 °C) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Tween-20** | Nonionic | $0.008\%$ | $1000$ | $12.0\text{ mN/m}$ | $10.5\text{ mN/m}$ |
| **Triton X-100** | Nonionic | $0.017\%$ | $650$ | $4.2\text{ mN/m}$ | $3.7\text{ mN/m}$ |
| **Tergitol (15-S-9)** | Nonionic | $0.0056\%$ | $700$ | $4.0\text{ mN/m}$ | $3.5\text{ mN/m}$ |
| **Sarkosyl** | Anionic | $0.40\%$ | $30$ | $10.0\text{ mN/m}$ | $8.8\text{ mN/m}$ |

### Background Protein (BSA) & Cooperative Binding
- **BSA baseline:** When background BSA ($c_{\text{BSA}}$ in `% w/v`) is present, BSA adsorbs as a proteinaceous monolayer (saturation at $c_{\text{sat}} = 0.25\%\text{ w/v}$, $K_{\text{ads}}\cdot c_{\text{sat}} = 50$, $\gamma_{\text{sat}} = 14.0\text{ mN/m}$ for Hexadecane 25 °C and $12.5\text{ mN/m}$ for Paraffin 68 °C), setting the aqueous baseline $\gamma_{\text{BSA}}(c_{\text{BSA}})$.
- **Cooperative binding with Sarkosyl:** Anionic Sarkosyl binds cooperatively to BSA with an effective capacity $\alpha \approx 0.5\text{ g}_{\text{Sarkosyl}}/\text{g}_{\text{BSA}}$, sequestering monomers so that $c_{\text{free}} = \max(0,\, c_{\text{Sarkosyl}} - \alpha c_{\text{BSA}})$ and shifting its apparent CMC upward to $\text{CMC}_{\text{app}} = \text{CMC}_0 + \alpha c_{\text{BSA}}$. Nonionic surfactants ($\alpha \approx 0$) out-compete BSA above their CMC, giving $\gamma_{\text{eff}} = \min\!\big(\gamma_{\text{BSA}}(c_{\text{BSA}}),\; \gamma_{\text{surf}}(c_{\text{free}})\big)$.

---

## 3. Single-Iteration Centroid Boost / Handicap

1. **Baseline at the flat interface ($\Delta z = 0$):**
   Given a base per-bead pull force $F_{\text{bead}}$ (read from the Pull Field Plot at the pore location), the unadjusted bead count and packet volume are:
   $$N_0 = \frac{F_{\text{cap,max}}}{F_{\text{bead}}}, \qquad V_0 = N_0 \frac{\frac{1}{6}\pi d_{\text{bead}}^3}{\phi}$$
   where $\phi = 0.60$ is the assumed random packing fraction. Expressing this relative to a reference sphere of diameter $D_{\text{pore}}$ ($V_{\text{sphere}} = \frac{1}{6}\pi D_{\text{pore}}^3$):
   $$r_0 = \frac{V_0}{V_{\text{sphere}}}$$

2. **Centroid shift at the hemispherical peak:**
   Modeling the packed packet as an effective sphere of radius $R_{\text{pkt}} = R_{\text{pore}}\,r_0^{1/3}$ whose leading edge sits at the hemispherical peak ($+R_{\text{pore}}$), its average axial shift toward the magnet is:
   $$\Delta z_{\text{avg}} = R_{\text{pore}}\left(1 - r_0^{1/3}\right)$$
   - Small packets ($r_0 \ll 1$) sit near $+R_{\text{pore}}$ and receive nearly the full peak boost.
   - A pore-diameter sphere ($r_0 = 1$) has its centroid at the original flat interface ($\Delta z_{\text{avg}} = 0$).
   - Larger packets ($r_0 > 1$) have their centroid behind the interface ($\Delta z_{\text{avg}} < 0$), resulting in a slight handicap.

3. **Updated estimate:**
   Using the field-gradient scaling ($+12\%$ per $0.1\text{ mm}$ closer to the magnet):
   $$F_{\text{eff}} = F_{\text{bead}} \times 1.12^{(\Delta z_{\text{avg}} / 0.1\text{ mm})}, \qquad N_1 = \frac{F_{\text{cap,max}}}{F_{\text{eff}}}, \qquad r_1 = \frac{V_1}{V_{\text{sphere}}}$$
