# Supporting Information

## A zero-shot machine-learned interatomic potential validates fixed-charge CO₂ adsorption energetics on shale kerogen

Rongwang Yin¹, Shaowei Zhang²,\*

¹ Basic Experiment and Training Center, Hefei University, Hefei 230601, P.R. China

² School of Computer Engineering, AnHui WenDa University of Information Engineering, HeFei 231201, P.R. China

\* Corresponding author: Shaowei Zhang, E-mail: swzhang189@163.com

---

## Contents

- **Table S1.** Per-site zero-shot MACE-MP-0 CO₂/CH₄ binding energies (kJ/mol) on the II-C kerogen monomer (20 heteroatom sites).
- **Supplementary Note.** Protocol-detail spot-checks referenced in §4.2 (periodic-framework check of site 16, cluster-radius convergence, buried-site relaxation).

---

## Table S1. Per-site zero-shot MACE-MP-0 binding energies (kJ/mol) on the II-C kerogen monomer

CO₂ and CH₄ were relaxed (BFGS, frozen monomer, force convergence 0.03 eV/Å) from an identical starting position at each of the 20 heteroatom sites (13 O + 5 N + 2 S). Fifteen sites expose an overlap-free BFGS starting direction at a 3.0 Å offset; the remaining five (four O and one thiophene-S) are sterically buried and were relaxed from a slightly larger 3.2 Å offset, completing the full set. ΔΔU = ΔU(CO₂) − ΔU(CH₄). Raw data: repository file `mlip/results/hetero_ch4_co2_sites_20.csv`.

| site | element | ΔU(CH₄) | ΔU(CO₂) | ΔΔU |
|---|---|---|---|---|
| 1 | N | −4.58 | −10.82 | −6.24 |
| 2 | N | +6.47 | −17.28 | −23.74 |
| 3 | O | −3.85 | −29.50 | −25.65 |
| 4 | O | −10.94 | −30.18 | −19.24 |
| 5 | S | −0.08 | −10.00 | −9.92 |
| 6 | N | −0.22 | −5.26 | −5.04 |
| 7 | O | −8.89 | −22.83 | −13.94 |
| 8 | N | −13.01 | −5.76 | +7.26 |
| 9 | O | −1.73 | −22.48 | −20.75 |
| 10 | O | −2.23 | −25.43 | −23.20 |
| 11 | S | +1.40 | −14.07 | −15.47 |
| 12 | N | +0.06 | −9.17 | −9.23 |
| 13 | O | −0.11 | −22.81 | −22.71 |
| 14 | O | −4.72 | −20.27 | −15.55 |
| 15 | O | −1.00 | −19.30 | −18.30 |
| 16 | O | −9.62 | −31.48 | −21.86 |
| 17 | O | +0.48 | −5.83 | −6.31 |
| 18 | O | −0.55 | −11.08 | −10.53 |
| 19 | O | −2.37 | −7.76 | −5.39 |
| 20 | O | −2.72 | −19.25 | −16.53 |

Element-resolved statistics (mean ± one standard deviation, over all 20 sites):

- **O** (n = 13): ΔU(CO₂) = −20.63 ± 7.86 kJ/mol, deepest −31.48 (site 16); ΔΔU mean −16.92 ± 6.16.
- **N** (n = 5): ΔU(CO₂) = −9.66 ± 4.34 kJ/mol, deepest −17.28 (site 2); ΔΔU mean −7.40 ± 9.92 (one site, #8, binds CH₄ more strongly than CO₂).
- **S** (n = 2): ΔU(CO₂) = −12.03 ± 2.04 kJ/mol, deepest −14.07 (site 11); ΔΔU mean −12.69 ± 2.78.

Observed ordering **O > S > N** for both the CO₂ binding energy and the enhancement; the S rank rests on n = 2 and is indicative only.

---

## Supplementary Note. Protocol-detail spot-checks referenced in §4.2

**Periodic-framework check of the deepest O site (site 16).** The isolated-monomer Q_st⁰ = 34.2 kJ/mol for site 16 (Table S1) was checked in the periodic GCMC box at 1.2 g/cm³, where neighbouring monomers approach the site to within 2.69 Å. Of the eight periodic copies of the site, the majority are sterically inaccessible to CO₂ at the protocol's 3.0 Å offset; the one cleanly accessible copy relaxes to ΔU = −24.95 kJ/mol (Q_st⁰ ≈ 27.7 kJ/mol), ≈6.5 kJ/mol weaker than the isolated value. The isolated-monomer value is therefore an upper bound on the deepest periodic CO₂ binding — periodic packing modestly reduces, rather than inflates, the deepest site.

**Cluster-radius convergence of the site binding energy.** A scan of ΔU(CO₂) versus the local-region radius r = 4–10 Å plus the full monomer shows the binding is already within ≈1–3 kJ/mol of the full-monomer value at r ≥ 6 Å. At the deepest O site (site 16) the CO₂ binding holds at −29.9 to −30.9 kJ/mol across r = 6–10 Å versus −31.7 kJ/mol for the full monomer; the shallower CH₄ binding is correspondingly noisier but of the same scale. This confirms the local-region truncation biases only the absolute insertion energy, not the site-minimum binding energy.

**Buried-site relaxation.** At site 17 the rigid CO₂ drifts 6.4 Å from its starting pocket to a neighbouring pocket in the classical field, illustrating the systematic classical-favouring behaviour of the five sterically-buried sites (four O, one thiophene-S) discussed in §4.2(vii).
