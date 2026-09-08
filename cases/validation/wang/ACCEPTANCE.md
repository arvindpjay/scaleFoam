# W-06 acceptance band — declared before any run

**Date declared: 3 September 2026.** This document is committed on its own, before
the five cases are built and launched, so that the criteria below cannot be
adjusted after the answer is known.

> **Correction, 3 September 2026, before any run.** The §5 attribution row for a
> low exponent originally leaned on the anchor's $5.22\times$ transport damping
> (ADR-067) as independent evidence that the closure is too restrictive. That
> reading is superseded: on the transported-excess water basis the 147.7 kJ/mol
> pair returns a Reynolds ratio of 0.0582 against Pääkkönen's measured 0.054, a
> damping of 1.37, and 54 kJ/mol gives 1.18 on the same basis. The 5.22 was an
> artefact of the ADR-018 reset, and the closure is near-transparent rather than
> four to five times too restrictive; what the pair shows is that the two
> calibration sources disagree about temperature dependence
> (the research repository). The row is reworded so
> that the closure is named as the first suspect on the exponent argument alone.
> No band and no threshold is changed by this correction.

Case family: `cases/validation/wang/re0618`, `re1084`, `re1390`, `re1729`, `re2104`.
Source: Wang, Li, Wang, Cui, Zhang, Liu and Li (2016), *Relationships between the
characteristics of CaCO3 fouling and the flow velocity in smooth tube*,
Experimental Thermal and Fluid Science; corpus key `F5N9JBCJ`; adopted as rung W-06
by ADR-065 Decision 3.

---

## 1. The quantity compared

Wang's Eq. 7 defines the **mean growth rate of fouling**

$$w = \frac{1}{A}\frac{\Delta m}{\Delta t},$$

where $\Delta m$ is the deposited mass increment on the inner tube wall, $A$ is the
inner wall area and $\Delta t$ is *the time to reach asymptote* (their Nomenclature,
paper p. 5). It is a **mass flux**, so no deposit density enters the comparison and
the ADR-031 prohibition on the dense-versus-porous basis does not apply
(ADR-065 Decision 3).

**Units.** Figure 9's printed ordinate is $w$ in **g/(m² h)**
(`F5N9JBCJ_fouling_growth_series.csv`, `y_unit_as_printed`; digitisation QA
`handoff/QA-RECHECK-A65QMVXS-F5N9JBCJ.md` line 15, "Fig 9 ... g/m²h, linear, no
multiplier"). The paper's own Nomenclature line prints kg/(h·m²)
(`input/parsed/F5N9JBCJ/paper.md` line 107). **The printed axis is taken as
authoritative and the Nomenclature line is recorded as a source defect**, on a
physical-plausibility check that does not depend on the run length: at
0.302 kg/(m² h) even 100 h of growth would deposit 30 kg/m², which at the calcite
density of 2710 kg/m³ is 11 mm of dense solid inside a tube of 3 mm radius. The
g/(m² h) reading gives 30 g/m², i.e. 11 µm dense, which is the right order for the
fouling resistances the same paper reports.

**Digitised values in scope** (`F5N9JBCJ_fouling_growth_series.csv`, curve
`fig9_w_vs_Re`, `figure_id` "Fig. 9", `panel` NOT APPLICABLE, `source_page` 37,
`in_scope_ADR059` TRUE):

| $Re$ | $u$ [m/s] | $w$ [g/(m² h)] | $w$ [kg/(m² s)] |
|---|---|---|---|
| 618  | 0.06 | 0.119 | $3.306\times10^{-8}$ |
| 1084 | 0.10 | 0.207 | $5.750\times10^{-8}$ |
| 1390 | 0.13 | 0.225 | $6.250\times10^{-8}$ |
| 1729 | 0.16 | 0.272 | $7.556\times10^{-8}$ |
| 2104 | 0.20 | 0.302 | $8.389\times10^{-8}$ |

Read uncertainty $\pm 0.005$ g/(m² h) on $w$ and $\pm 10\ \%$ on $Re$ (both from the
CSV's own `read_uncertainty_*` columns; the $Re$ figure is the paper's stated
velocity uncertainty). Wang's Moffat analysis gives $\pm 20\ \%$ on the fouling
resistance and the overall coefficient (their §3.5), which is the closest thing the
paper offers to an uncertainty on $w$ itself.

**Points out of scope.** $Re = 2604$ and above are excluded by ADR-065 Decision 3:
past the peak at $Re \approx 2100$ Wang attribute the fall to removal, and scaleFoam
carries no removal term in this case family. They are not compared and no verdict is
taken from them.

**The model-side quantity.** The plate-averaged calcite deposition mass flux over
the matched window, $\bar{\phi}_d$ in kg/(m² s), formed as the calcite inventory
increment over the window divided by the window length and by the wetted inner wall
area, from the `calciteIntegral` and `wallArea` function objects — the same
construction the anchor family uses in `post_matched_window.py`.

---

## 2. The matched averaging window, and the one place it cannot be matched

Wang's $\Delta t$ is the time to reach the asymptote, which for this apparatus is
hundreds to thousands of hours. That is not reachable in a coupled CFD–chemistry run
and no attempt is made to reach it. The window is matched **in kind, not in length**:
both sides are a deposited-mass increment divided by an elapsed time and a wall area.

The model window is **1200 to 3600 s of the production phase**, chosen because the
anchor's rate is constant to seven figures over 305 to 1805 s at this configuration
(ADR-085 Decision 1) and because the longest tube residence time in this family is
16.7 s at $Re = 618$, so the concentration field is quasi-steady by 1200 s with two
orders of magnitude to spare. The window and its start are fixed here and are not
moved after the runs.

**The mismatch is one-sided and is stated in advance.** Wang's $w$ averages over the
induction period and the negative-$R_f$ period as well as the growth period
(CSV `conversion_note`: "AVERAGED OVER THE WHOLE RUN INCLUDING THE INDUCTION AND
NEGATIVE-$R_f$ PERIODS"). The induction gate of ADR-074 is **off** in this family, so
the model deposits from $t = 0$ and its window lies entirely in the growth phase.
The model's $\bar{\phi}_d$ is therefore structurally **high** relative to $w$ by
roughly $\Delta t_{\mathrm{asy}} / (\Delta t_{\mathrm{asy}} - t_{\mathrm{ind}})$.
Wang's roughness delay times (their Fig. 8) are a small fraction of the time to
asymptote, so this bias is expected to be tens of percent, not a factor; it is
carried inside the magnitude band of §4 and not corrected for.

---

## 3. Primary criterion — the velocity scaling of the transport closure

W-06 exists to test the transport closure across the laminar branch, not to
re-test the kinetic calibration, which is fixed at the anchor and known to sit at
0.213 of the corrected Pääkkönen target (ADR-086 Decision 1). The primary criterion
is therefore on the **shape** of $w(Re)$, which is independent of any constant
multiplying the rate.

**Measured.** A least-squares fit of $\ln w$ against $\ln Re$ over the five in-scope
points gives

$$w \propto Re^{\,p},\qquad p_{\mathrm{exp}} = 0.754,$$

with point residuals of $+4.4, -8.3, +1.7, -0.8, +3.6\ \%$. Propagating the CSV's own
$\pm 0.005$ g/(m² h) and $\pm 10\ \%$ $Re$ uncertainties through the same fit by Monte
Carlo (20 000 draws) gives a standard deviation of $0.086$ on $p$.

**Band.** The model is **within band on the primary criterion** if the exponent
fitted the same way to the five simulated points satisfies

$$0.58 \le p_{\mathrm{sim}} \le 0.93,$$

that is $p_{\mathrm{exp}} \pm 2\sigma$ with $\sigma = 0.086$ rounded to $\pm 0.17$.

**What is expected, declared now.** A transport-limited laminar tube in the Graetz
entrance regime gives $Sh \propto (Re\,Sc\,d/L)^{1/3}$ and therefore
$p = 1/3$; the fully developed limit gives $p = 0$. The Damköhler number of this
model family is a lower bound of 6 to 21 (ADR-073 Decision 3), so the model is
transport-dominated and $p_{\mathrm{sim}}$ is expected near $1/3$, **outside the band
on the low side**. Wang's own $p = 0.75$ is close to the $Re^{0.716}$ that Hasson
reports and that Wang cite. Declaring this before the run is the point of the
document: if $p_{\mathrm{sim}} \approx 1/3$ the result is a measured discrepancy in a
second apparatus and a second flow regime, not a surprise.

**Direction of the omitted removal term.** Removal grows with wall shear and
therefore with $Re$, so the measured $p_{\mathrm{exp}} = 0.754$ is *suppressed* by
removal relative to a deposition-only experiment. A deposition-only model should
therefore predict an exponent **at or above** $0.754$ if its transport closure were
right. The omission cannot excuse an exponent below the band; it makes a low
exponent worse, not better.

---

## 4. Secondary criterion — magnitude

**Band.** The model is **within band on magnitude** if, at every one of the five
in-scope points,

$$\frac{1}{3} \le \frac{\bar{\phi}_{d,\mathrm{sim}}}{w_{\mathrm{exp}}} \le 3 .$$

**Why a factor of three and not less.** The band is the product of contributions
that are individually documented and that this case does not resolve:

1. **Digitisation.** $\pm 0.005$ g/(m² h) is $\pm 4.2\ \%$ at $Re = 618$ and
   $\pm 1.7\ \%$ at $Re = 2104$; $Re$ itself is $\pm 10\ \%$
   (`F5N9JBCJ_fouling_growth_series.csv`).
2. **Wang's own uncertainty.** $\pm 20\ \%$ on $R_f$ and $K$ (their §3.5).
3. **The prefactor is provisional.** $A_r = 1.366$ mol/(m² s) is held, not refitted
   (ADR-086 Decision 1; ADR-067 Decision 6 forbids fitting it to the unreachable
   Pääkkönen target). Grid convergence moves the plate rate $-7.1\ \%$ from level 1
   to level 2 and $-1.3\ \%$ from level 2 to level 3, i.e. about $-5.9\ \%$ on $A_r$
   through the measured elasticity (ADR-085 Decision 1). More seriously, the anchor
   itself reproduces only 0.213 of the corrected Pääkkönen target (ADR-086), so a
   systematic factor of order 3 to 5 is already on the record for this parameter set
   in a different apparatus and regime.
4. **The reaction order is assumed, not fitted.** $n = 2$ on regime grounds
   (ADR-064); S-06 measures a $2.16\times$ spread in fouling rate across
   $n = 1.3, 2.0, 2.9$, which is $\times/\div\,1.47$ about the centre.
5. **The removal term is omitted.** On the rising branch removal is weakest — that is
   Wang's own mechanistic reason for the branch and the reason ADR-065 scoped W-06 to
   it — but it is not zero, so the model is biased high by an unquantified amount
   that increases with $Re$.
6. **The window mismatch of §2** biases the model high by tens of percent.
7. **Buoyancy is not carried.** The axisymmetric reduction cannot represent the
   secondary flow of a heated horizontal tube. The Richardson number is small
   ($Gr/Re^2 \le 0.018$, §5 of the case README), but $Ra \approx 2.6\times10^{4}$, so
   a secondary flow may enhance wall transport in the real tube and bias the model
   **low**.

Contributions 3 and 4 alone span more than a factor of three between them. A tighter
band would be a claim this parameter set has not earned; a looser one would make the
criterion untestable.

---

## 5. What is concluded outside the band

The two criteria are diagnostic in combination, and the attribution is fixed here.

| $p_{\mathrm{sim}}$ | magnitude ratio | verdict and what is held responsible |
|---|---|---|
| in band | in band | **W-06 PASS.** The transport closure carries across the laminar branch of an independent apparatus at the anchor's parameter set. |
| in band | low, outside | **PASS on the closure, FAIL on the calibration.** The velocity scaling is right and a constant is wrong. Held responsible: the kinetic prefactor $A_r$ and the transport damping it was fitted through, i.e. the ADR-067 finding reproduced in a second apparatus and a second flow regime. This strengthens rather than weakens the ADR-067 argument, because a constant offset with the right scaling cannot be a transport-closure defect. |
| in band | high, outside | **FAIL on the omitted removal term.** With the scaling right, an over-prediction on the branch where removal is weakest bounds the removal flux from below and is reported as that bound, in the manner ADR-065 Decision 3 specifies for the $Re > 2100$ points. |
| below band | any | **FAIL on the exponent; the near-wall transport closure is the first suspect.** This is the outcome the physics predicts (§3). Named first: the near-wall mass-transfer closure — the wall-normal mesh and reactive-zone depth (`chemistryLayers`, `chemistryDepth`), the near-wall treatment of the Schmidt number, and the assumption that the deposition flux is set by a Graetz-type entrance boundary layer alone. A measured $Re^{0.75}$ against a predicted $Re^{1/3}$ says the model's mass-transfer coefficient depends too weakly on velocity. The second candidate is the reduction itself: the neglected buoyant secondary flow of §4.7 strengthens with $Re$ in a heated horizontal tube, so part of a low exponent may be geometry rather than closure. The verdict is **not** attributed to $A_r$, $E_a$ or $n$, none of which can change the exponent of a transport-controlled rate. |
| above band | any | **FAIL, and the transport limitation is not operative.** An exponent above 0.93 means the rate is following the wall temperature or the kinetics rather than the transport, which contradicts the $Da_{mt} \ge 6$ lower bound. Held responsible first: the imposed wall-temperature profile and the chemistry's response to it, checked by re-reading $\Omega$ at the wall against the recorded 5.72. |

A failure on either criterion is reported as a result of W-06, not as a reason to
re-tune a parameter. No parameter in this family is adjusted after the runs; any
refit is a separate, dated decision with its own record.

---

## 6. What W-06 does not test

- **The conjugate thermal coupling.** The wall-to-bulk difference is about 2.5 K and
  $\Omega$ rises only from 5.72 to 5.998 across it, a factor 1.049, against W-04's
  2.97 to 11.29 across roughly 45 K (`project/VALIDATION.md`, W-06 note; ADR-065
  Decision 6). The wall temperature is imposed in this family, so the coupling is not
  exercised at all and no claim about it may be taken from W-06.
- **The removal closure's functional form**, which Wang's twelve asymptotes can
  discriminate but only through Fig. 2, not Fig. 9
  (the research repository).
- **The induction gate** (ADR-074), which is off.
