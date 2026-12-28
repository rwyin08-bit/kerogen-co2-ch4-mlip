# A zero-shot machine-learned interatomic potential validates fixed-charge CO₂ adsorption energetics on shale kerogen

**Rongwang Yin**¹, **Shaowei Zhang**²,*

¹ Basic Experiment and Training Center, Hefei University, Hefei 230601, P.R. China
² School of Computer Engineering, AnHui WenDa University of Information Engineering, HeFei 231201, P.R. China
\* Corresponding author: Shaowei Zhang — swzhang189@163.com

This repository accompanies the paper *"A zero-shot machine-learned interatomic potential validates fixed-charge CO₂ adsorption energetics on shale kerogen"*. It contains the input structures, simulation workflows, analysis scripts, and the datasets generated and analyzed during the study.

---

## Overview

Competitive adsorption of CH₄ and CO₂ in shale kerogen governs both shale-gas production and geological CO₂ sequestration. Molecular simulation of this problem has long been limited by the fixed point charges of classical force fields, which omit the induced polarization and charge transfer that a CO₂ quadrupole experiences at the polar O/N functional groups of kerogen. Here we benchmark a **zero-shot machine-learned interatomic potential (MACE-MP-0)** against a **classical grand-canonical Monte Carlo (GCMC) baseline** (Dreiding + TraPPE in RASPA2) and against **experimental data** for CH₄ on type I kerogen at 333 K, and use the two arms' opposite deviations from experiment to isolate the dispersion error (CH₄) — while showing that the fixed-charge electrostatic description of CO₂ is consistent with the self-consistent MLIP (no overbinding).

**Key findings**

- At the corrected 1.2 g/cm³ framework density, the classical arm underpredicts the experimental CH₄ Henry constant by ≈24% (K_H = 0.114 vs 0.150 mmol·g⁻¹·MPa⁻¹) and the saturation capacity by ≈62% (q_m = 0.163 vs 0.428 mmol/g), with a zero-coverage isosteric heat Q_st⁰ = 22.9 kJ/mol; a pristine type I-A control is non-porous, so the capacity shortfall reflects kerogen maturity/aromatization rather than a simple type mismatch.
- The zero-shot MLIP arm reproduces Q_st⁰ = 15.2 kJ/mol at oxygen sites (inside the experimental 12–20 kJ/mol window) but lacks dispersion, so the two arms bracket the experimental CH₄ dispersion in opposite directions.
- Extended to CO₂, the zero-shot MLIP binds up to 25.7 kJ/mol more strongly than CH₄ at polar O sites (deepest Q_st⁰ = 34.2 kJ/mol, inside the 25–35 kJ/mol literature range). A like-for-like, site-resolved comparison shows the fixed point charges do *not* overbind CO₂: the deepest O-site Q_st⁰ is 30.2 kJ/mol classically versus 34.2 kJ/mol for the MLIP, and the two arms agree to ≈5 kJ/mol across 20 heteroatom sites.
- The earlier 34 kJ/mol "point-charge overbinding" and 5.8 kJ/mol "polarization" are numerical artifacts of a 12.8 Å hard-cutoff Coulomb and a non-rigid adsorbate relaxation. Like-for-like (rigid all-atom OPLS-AA CH₄, site-resolved BFGS at the same 20 O/N/S sites), the sole systematic model gap is CH₄ dispersion: the classical field binds CH₄ ≈4–9 kJ/mol more strongly than the dispersion-less MLIP, and a reduced-scale MLIP binary GCMC confirms the resulting selectivity overestimation directionally (S = 7–18 vs the classical 1.8–5.2).

---

## Repository structure

```
.
├── README.md                       # this file
├── LICENSE                         # MIT
├── run_all.sh                      # one-shot three-arm CH₄ pipeline (classical + Widom + MLIP + comparison)
├── models/                         # kerogen input structures (Ungerer & Collell 2015)
│   ├── kerogen_II-C.sci            # II-C monomer (C₂₄₂H₂₁₉N₅O₁₃S₂, 481 atoms) with bonds
│   ├── kerogen_II-C.data           # monomer as LAMMPS data
│   ├── kerogens_xyz/               # six monomers (I-A … III-A) as .xyz
│   └── build_kerogen_box.py        # amorphous multi-monomer box builder
├── classical_gcmc/                 # classical-force-field arm (RASPA2 + LAMMPS)
│   ├── equilibrate.lmp             # LAMMPS MD equilibration (Dreiding, 14 Å LJ + tail)
│   ├── relax_1.2.in                # affine compaction to 1.2 g/cm³ + re-relaxation
│   ├── scale_to_density.py         # density scaling (0.9518) helper
│   ├── kerogen_relaxed*.data       # equilibrated framework (LAMMPS data, various stages)
│   ├── Frameworks/                 # self-contained RASPA2 frameworks (kerogen / kerogen_co2 / kerogen_binary)
│   ├── pseudo_atoms.def            # Dreiding LJ parameters (H, C, O, N, S)
│   ├── methane.def / co2.def       # TraPPE CH₄ / CO₂ molecule definitions
│   ├── force_field_mixing_rules.def# Lorentz–Berthelot mixing
│   ├── gasteiger_charges.py        # RDKit Gasteiger–Marsili charges for the charged arms
│   ├── simulation_ch4.input        # RASPA2 GCMC input (CH₄, uncharged)
│   ├── simulation_co2.input        # RASPA2 GCMC input (CO₂, Ewald)
│   ├── simulation_binary.input     # RASPA2 GCMC input (equimolar CO₂/CH₄)
│   ├── run_isotherm.py             # CH₄ isotherm loop + result parsing
│   ├── run_isotherm_co2.py         # CO₂ isotherm loop
│   ├── run_binary_isotherm.py      # binary competitive isotherm loop
│   ├── setup_binary_gcmc.py        # binary force-field/GCMC setup
│   ├── lammps_to_raspa_cif.py      # LAMMPS data → RASPA .cif conversion
│   └── classical_*.csv             # results: CH₄ / CO₂ / binary isotherms at 1.2 g/cm³
├── mlip/                           # zero-shot MLIP arm (MACE-MP-0)
│   ├── gcmc_mc.py                  # pure-Python GCMC (--pot lj | mace), with overlap check
│   ├── widom_henry.py              # Widom insertion Henry constant (--pot lj | mace)
│   ├── gas_hetero_binding.py       # BFGS site binding → Q_st (CO₂/CH₄ heteroatom scan)
│   ├── classical_site_bfgs.py      # like-for-like classical site-resolved BFGS (CO₂, rigid + untruncated Coulomb → 30.2 vs 34.2, no overbinding)
│   ├── classical_ch4_bfgs.py       # like-for-like all-atom CH₄ (OPLS-AA) site-resolved BFGS (dispersion gap ≈4–9 kJ/mol)
│   ├── gas_binding.py              # single-molecule binding-energy helper
│   ├── ch4_binding.py              # CH₄ site binding
│   ├── ch4_benzene_benchmark.py    # benzene dispersion sanity benchmark
│   ├── gcmc_mace.lmp               # alternative LAMMPS `fix gcmc` + MACE route
│   ├── ch4_mace.mol                # all-atom CH₄ template for insertion
│   ├── deepmd_input.json           # DP-GEN / DeePMD-kit training templates (future work)
│   ├── dpgen_param.json
│   ├── mlip_CH4_T333.csv           # MACE-MP-0 CH₄ isotherm (reduced-step, trend)
│   ├── lj_CH4_T333.csv             # pure-Python LJ GCMC cross-check
│   └── results/                    # site-resolved binding energies (CH₄ / CO₂) + assessment
├── analysis/                       # fitting, comparison, and publication figures
│   ├── make_paper_figures.py       # Fig.3–5 (three-way CH₄ / CO₂ polarization / binary)
│   ├── make_structure_figure.py    # Fig.1 (kerogen structure, 2 panels)
│   ├── density_sensitivity.py      # Fig.2 (density sensitivity of classical CH₄ capacity)
│   ├── three_way_compare.py        # MLIP vs classical vs experiment
│   ├── isotherm.py                 # Langmuir / D-A isotherm fitting
│   ├── isosteric_heat.py           # isosteric heat (Clausius–Clapeyron)
│   ├── co2_ch4_site_compare.py     # CO₂ vs CH₄ site-energy comparison
│   ├── hetero_scan_analyze.py      # heteroatom site-scan analysis
│   └── fig*.png                    # published figures (300 dpi)
├── data/
│   └── experimental/               # digitized Li-2018 CH₄ isotherm + source notes
└── setup/                          # environment setup (WSL2, RASPA2 GCC-15 patch)
    ├── fix_raspa2.sh
    └── wsl2_setup.sh
```

---

## Software requirements

| Tool | Version used | Purpose |
|---|---|---|
| Python | ≥ 3.9 | all analysis / in-house GCMC scripts |
| NumPy, Matplotlib | — | analysis and figures |
| ASE | — | structure I/O for the MLIP arm |
| LAMMPS | stable 22Jul2025 | MD equilibration (classical arm) |
| RASPA2 | — | classical GCMC (Dreiding + TraPPE) |
| MACE-torch | v0.3.16 | zero-shot MLIP (`mace_mp`, `medium` model = MACE-MP-0) |
| RDKit | — | Gasteiger–Marsili charges |

> The MACE-MP-0 pretrained weights are **not** committed to this repository; they are downloaded automatically on first use by `mace_mp(model="medium")` from the MACE foundation-models registry.

---

## Reproducing the results

### 1. Framework construction and equilibration

```bash
# Build the amorphous 8-monomer framework (monomers already in models/)
python models/build_kerogen_box.py models/kerogen_II-C.sci --n 8 --out models/kerogen_box.data

# MD equilibration (Dreiding): minimize → 600 K NVT mixing → 50 000 atm NPT → 333 K/1 atm annealing
lmp -in classical_gcmc/equilibrate.lmp

# Compact to 1.2 g/cm³ and re-relax (produces kerogen_relaxed_1.2_relaxed.data)
lmp -in classical_gcmc/relax_1.2.in
python classical_gcmc/scale_to_density.py
```

### 2. Classical GCMC (RASPA2)

```bash
# CH₄ single-component isotherm (→ classical_CH4_1.2.csv)
bash classical_gcmc/run_classical_pipeline.sh 8 lmp raspa
python classical_gcmc/run_isotherm.py

# CO₂ single-component isotherm (charged, Ewald; → classical_CO2_1.2.csv)
python classical_gcmc/run_isotherm_co2.py

# Equimolar CO₂/CH₄ competitive isotherm (→ classical_binary_CO2_CH4_1.2.csv)
python classical_gcmc/run_binary_isotherm.py
```

### 3. Zero-shot MLIP (MACE-MP-0)

```bash
# CH₄ isotherm via the pure-Python GCMC (local-region energy approximation)
python mlip/gcmc_mc.py --framework classical_gcmc/Frameworks/kerogen/kerogen.cif \
    --pot mace --model medium --monomers 8 --T 333 \
    --pmin 0.1 --pmax 30 --npoints 8 --out mlip_CH4_T333.csv

# Site-resolved CO₂/CH₄ binding energies → isosteric heat (BFGS relaxation)
python mlip/gas_hetero_binding.py --gas co2 --host ... --sites ...
```

### 4. Comparison and figures

```bash
python analysis/three_way_compare.py \
  --mlip mlip_CH4_T333.csv \
  --classical classical_gcmc/classical_CH4_1.2.csv \
  --exp data/experimental/CH4_isotherm_reference.csv --plot

python analysis/make_paper_figures.py     # Fig.3–5
python analysis/make_structure_figure.py  # Fig.1
python analysis/density_sensitivity.py    # Fig.2
```

The sub-directory `README.md` files (`classical_gcmc/`, `mlip/`, `data/experimental/`) document the individual workflows in more detail.

---

## Summary of key results

| Quantity | Classical (Dreiding+TraPPE) | MLIP (MACE-MP-0) | Experiment |
|---|---|---|---|
| CH₄ Henry constant K_H (mmol·g⁻¹·MPa⁻¹) | 0.114 | — | 0.150 (Li 2018) |
| CH₄ saturation capacity q_m (mmol/g) | 0.163 | — | 0.428 |
| CH₄ zero-coverage Q_st⁰ (kJ/mol) | 22.9 | 15.2 (O-site) | 12–20 (Rexer 2013: 19.2) |
| CO₂ deepest O-site Q_st⁰ (kJ/mol) | 30.2 | 34.2 | 25–35 |
| CO₂ ensemble Q_st⁰ (kJ/mol) | 28.4 (Widom) | — | — |
| CO₂ classical − MLIP, 20-site mean (kJ/mol) | −2.8 | — | — |
| CH₄ like-for-like dispersion gap (kJ/mol) | ≈4–9 (site-mean) | — | — |
| Mixture selectivity S (fixed-charge baseline) | 1.8–5.2 (0.1–30 MPa) | 7–18 (directional) | 2–10 (typical) |

---

## License

The code in this repository is released under the [MIT License](LICENSE). The kerogen monomer structures originate from Ungerer & Collell (*Energy & Fuels* 29, 91, 2015); please cite that source if you reuse them.

## Citation

If you use this code or these data, please cite the associated paper:

> Yin, R.; Zhang, S. A zero-shot machine-learned interatomic potential validates fixed-charge CO₂ adsorption energetics on shale kerogen. *ACS Omega* (submitted).

## Data availability

The datasets generated and analyzed during the current study are available in this public repository. No external proprietary or confidential field data were used.
