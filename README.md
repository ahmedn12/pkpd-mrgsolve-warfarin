# PK-PD Exposure-Response Modeling with mrgsolve
**Warfarin · Emax · Indirect Response · Effect Compartment · Hysteresis · Therapeutic Equivalence | R**

## Overview
Full PK-PD exposure-response modeling workflow for warfarin using mrgsolve,
implemented in R. Covers the complete pharmacometrics E-R pipeline: model
specification in mrgsolve C++ syntax, hysteresis identification and correction
via effect compartment, population simulation with IIV, dose-response
characterization, Emax model fitting, and therapeutic equivalence assessment —
directly applicable to FDA generic drug BE reviews.

---

## Why Warfarin?

Warfarin (anticoagulant, narrow therapeutic index) is the canonical PK-PD
teaching example because:

- **Slow PD response:** INR peaks 24-36h after plasma Cmax → obvious hysteresis
- **Indirect mechanism:** inhibits Vitamin K epoxide reductase → precursor
  depletion → reduced clotting factor synthesis → INR increase
- **Narrow therapeutic window:** INR 2-3 (too low = clot, too high = bleed)
- **Well-characterized IIV:** CYP2C9/VKORC1 genetics drive 10-fold dose variability
- **Classic FDA E-R dataset:** used in FDA guidance examples

---

## Model Structure

### PK: 2-compartment oral
```
Depot → Central ⇌ Peripheral
         ↓
      Clearance
```

### Effect compartment (corrects hysteresis)
```
Ce' = ke0 × (Cc - Ce)     ke0 = 0.25 h⁻¹
```
The effect site equilibrates slowly — this introduces the 12h lag between
peak plasma (Cmax at ~2h) and peak INR (at ~36h).

### PD: Indirect response with sigmoid-Emax inhibition
```
dINR/dt = kin × (1 - Imax × Ceⁿ / (IC50ⁿ + Ceⁿ)) − kout × INR
```
Warfarin inhibits Vitamin K recycling → reduced synthesis of clotting factors
→ INR rises as existing factors are eliminated (turnover rate kout).

---

## mrgsolve Model Block Structure

```cpp
$PARAM   // typical population parameters
$OMEGA @block  // IIV variance-covariance (correlated if off-diagonal)
$SIGMA   // residual error variances
$CMT     // compartment names
$MAIN    // individual parameter computation (pre-ODE)
$ODE     // differential equations (C++ syntax, dxdt_ prefix)
$TABLE   // derived outputs and residual error application
```

**Key advantage over deSolve/rxode2:** mrgsolve compiles to native C++ —
population simulations of 500+ subjects run in seconds.

---

## Key Results

| Analysis | Finding |
|---|---|
| Hysteresis | INR peaks 12h after Cmax — counter-clockwise loop in Cc-E plane |
| Effect compartment | ke0 = 0.25 h⁻¹ corrects hysteresis → tight Ce-INR relationship |
| Dose-response | 10–15 mg achieves INR 2–3; Emax saturation above 20 mg |
| Population IIV | IC50 IIV (CV 32%) dominates PD variability |
| Therapeutic window | 10 mg: ~60% subjects in INR 2–3 range at 48h |
| BE assessment | GMR within 80–125%; PD INR ratio within 85–115% |

---

## Therapeutic Equivalence Section

The most regulatory-relevant section for FDA DQMM:

```
Reference: 10 mg warfarin, Frel = 1.00
Generic:   10 mg warfarin, Frel = 0.90 (10% lower bioavailability)

PK BE: AUC GMR 90% CI — does it fall within 80-125%?
PD TE: INR peak ratio — does it remain within ±15% of reference?
```

This directly mirrors the PBPK-based BE framework for non-oral products —
the same model-integrated evidence concept applied to a systemic E-R endpoint.

---

## Features
- mrgsolve model in C++ block syntax (compiles natively)
- 2-compartment PK + effect compartment + indirect PD response
- Hysteresis identification (Cc vs INR loop) and correction (Ce vs INR)
- Dose-response: 7 dose levels, AUC-INR Emax curve
- Time in therapeutic range (TTR) by dose
- Population simulation (N=500) with `$OMEGA @block` IIV
- Prediction intervals (5th–95th, 25th–75th percentile bands)
- % population in INR 2–3 over time
- Emax model fitting to population E-R data (`nls`)
- Therapeutic equivalence: PK GMR + 90% CI + PD equivalence test

## Files
- `pkpd_mrgsolve_warfarin.ipynb` — R implementation (mrgsolve)

## Tools
R · mrgsolve · tidyverse · patchwork · knitr · kableExtra · broom

## Installation
```r
install.packages(c('mrgsolve', 'tidyverse', 'patchwork',
                   'knitr', 'kableExtra', 'broom'))
```

---

## Regulatory Context

**FDA Guidance: Exposure-Response Relationships (2003)**
- E-R analysis required for all NME submissions
- Model should characterize relationship between exposure metric and PD endpoint
- Quantify variability and identify covariates that explain IIV in E-R

**Therapeutic equivalence (FDA BE framework):**
- PK BE (AUC GMR within 80–125%) is necessary but not always sufficient
- For narrow therapeutic index drugs (warfarin, phenytoin, lithium):
  FDA may require demonstration of PD equivalence in addition to PK BE
- mrgsolve simulation enables model-integrated evidence for PD equivalence
  without requiring additional clinical studies

**Connection to DQMM work:**
- Same E-R framework applies to topical products (local tissue conc → effect)
- Population simulation approach identical to population variability analysis
  in topical BE PBPK model
- mrgsolve omega block = same IIV structure as nlmixr2 PopPK model

---

## References

1. FDA Guidance for Industry: Exposure-Response Relationships — Study Design,
   Data Analysis and Regulatory Applications (2003)
2. Elmokadem A et al. mrgsolve: Pharmacometric and Systems Pharmacology
   Simulations in R. J Stat Softw 2019;82(9)
3. Holford NHG. Clinical pharmacokinetics and pharmacodynamics of warfarin.
   Clin Pharmacokinet 1986;11(6):483-504
4. Sheiner LB, Stanski DR, Vozeh S et al. Simultaneous modeling of
   pharmacokinetics and pharmacodynamics. Clin Pharmacol Ther 1979;25(3):358-371
5. Gabrielsson J, Weiner D. Pharmacokinetic and Pharmacodynamic
   Data Analysis (5th ed). Swedish Pharmaceutical Press 2016

---

## Author
Nadia Tasnim Ahmed, PhD
Pharmaceutical Data Scientist | PBPK · PK-PD · Regulatory Science
github.com/ahmedn12
