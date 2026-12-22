# The ALPB model of kekule-alpb

Units are nm, kJ/mol and e throughout. Atoms are indexed by `i` and `j`, `x_i`
is a position and `r` the distance of a pair. The model is the one the
parameter sets were fitted with, version 3 of the specification of
[alpb-ff](https://github.com/choutkaj/alpb-ff) (its `docs/MODEL.md`), whose
fitting code made the sets; changing an equation invalidates them.

## Energy

```text
W = E_GB + E_shape + E_ST + E_HB + E_shift
```

| Component key | Term |
| --- | --- |
| `alpb.generalized_born` | `E_GB`, screening and self energy of the charges |
| `alpb.shape` | `E_shape`, the ALPB correction for shape and net charge |
| `alpb.surface_tension` | `E_ST` |
| `alpb.hydrogen_bond` | `E_HB` |
| `alpb.shift` | `E_shift`, a constant of the parameter set |

### Born radii

With the intrinsic radius `R_i`, the offset `o`, the reduced radius
`a_i = R_i - o` and the descreening radius `S_j = s_j a_j`, every other atom at
any distance descreens atom `i` by

```text
L = max(a_i, |r - S_j|),  U = r + S_j
g_ij = 0                                                          if a_i >= U, else
g_ij = 1/L - 1/U + (r/4)(1/U^2 - 1/L^2) + ln(L/U)/(2r) + (S_j^2/(4r))(1/L^2 - 1/U^2)
       + [2 (1/a_i - 1/L)  if a_i < S_j - r]
psi_i = (a_i/2) sum_j g_ij
Phi_i = alpha_o psi_i - beta_o psi_i^2 + gamma_o psi_i^3
B_i   = c / (1/a_i - tanh(Phi_i)/R_i)
```

### Electrostatics

`k = 138.93545764438198` is the Coulomb constant, `eps` the permittivity of the
solvent, and `Q` the net charge. The sums include bonded pairs and, as
`f_ii = B_i`, every atom with itself.

```text
K       = (k/2) (1/eps - 1) / (1 + alpha/eps)
E_GB    = K sum_i sum_j q_i q_j / f_ij
f_ij    = r + b t^-16,   b = sqrt(B_i B_j),   t = 1 + zeta r / (16 b)
E_shape = K (alpha/eps) Q^2 / A
```

The electrostatic size `A` comes from the inertia tensor of spheres with the
radii `R_i`:

```text
V = sum_i R_i^3,   c = sum_i R_i^3 x_i / V,   v_i = x_i - c
I = sum_i R_i^3 [(|v_i|^2 + (2/5) R_i^2) 1 - v_i v_i^T]
A = sqrt(det(I)^(1/3) / ((2/5) V))
```

### Surface

Each atom has a sphere of radius `P_i = rho_i + p`, the surface radius plus the
probe. Its area is sampled at the points `n_k` of a Lebedev grid with weights
`w_k` that sum to 1. The switch of half-width `w` makes it smooth:

```text
s(u) = 1/2 + 3u/(4w) - u^3/(4w^3)   for |u| < w;  0 below, 1 above
A_i  = 4 pi (P_i^2 + w^2/5) sum_k w_k prod_{j != i} s(|x_i + P_i n_k - x_j| - P_j)
E_ST = sum_i gamma_i A_i
E_HB = sum_i h_i q_i^2 A_i / (4 pi P_i^2)
```

### Examples

With `eps = 78.5`, `alpha = 0.571412`, `zeta = 1.028`, `c = 1`, `o = 0.009`,
`(alpha_o, beta_o, gamma_o) = (1, 0.8, 4.85)`, `R = 0.2` and `s = 0.8`:

| Solute | `E_GB` | `E_shape` | `dE/dr` |
| --- | --- | --- | --- |
| One charge of -1 | -356.477350550 | -2.47807823210 | |
| +1 and -1, 1 nm apart | -576.872418328 | 0 | -135.307293109 |
| -1 and -1, 1 nm apart | -848.718857120 | -3.88377849616 | 136.450244248 |

An isolated sphere with `P = 0.31` and `w = 0.03` has the area 1.20989016275.

## Parameters per element

Every atom takes the five values of its element: the intrinsic radius `R_i`,
the descreening factor `s_i`, the surface radius `rho_i`, the surface tension
`gamma_i` and the hydrogen-bond strength `h_i`. Nothing else decides them:
no bond, formal charge, aromaticity or hybridization enters, apart from what
the partial charges carry. A set without the element of an atom cannot
prepare a potential for it (`AlpbError::MissingParameter`, which names the
atom and the element). The other constants of the equations are globals of
the set.

The bundled sets keep `R_i = rho_i`, the D3 van der Waals radius of the
element (Grimme et al., J. Chem. Phys. 132, 154104 (2010)), and fit, per
solvent and charge model, `s_i`, `gamma_i` and `h_i` of every element and the
globals `c`, `o`, `p` and `E_shift`, as xTB does (Ehlert et al. 2021). The
code reads all values from the file.

## Solvents

A set belongs to one solvent, and the model reads only its permittivity
`eps`, a global of the set. The bundled sets cover the 25 solvents of xtb's
ALPB model, `AlpbSolvent::all`, each with its permittivity at 298 K from
alpb-ff's `spec/solvents.json`. `AlpbSolvent::find` takes the identifier, the
name or a name xtb uses:

| Identifier | Name | xtb names | `eps` |
| --- | --- | --- | --- |
| `acetone` | acetone | `acetone` | 20.493 |
| `acetonitrile` | acetonitrile | `acetonitrile` | 35.688 |
| `aniline` | aniline | `aniline` | 6.8882 |
| `benzaldehyde` | benzaldehyde | `benzaldehyde` | 18.22 |
| `benzene` | benzene | `benzene` | 2.2706 |
| `dichloromethane` | dichloromethane | `ch2cl2`, `dichloromethane` | 8.93 |
| `chloroform` | chloroform | `chcl3`, `chloroform` | 4.7113 |
| `carbon_disulfide` | carbon disulfide | `cs2`, `carbondisulfide` | 2.6105 |
| `dioxane` | 1,4-dioxane | `dioxane` | 2.2099 |
| `dmf` | N,N-dimethylformamide | `dmf`, `dimethylformamide` | 37.219 |
| `dmso` | dimethyl sulfoxide | `dmso`, `dimethylsulfoxide` | 46.826 |
| `ethanol` | ethanol | `ethanol` | 24.852 |
| `ether` | diethyl ether | `ether`, `diethylether` | 4.24 |
| `ethyl_acetate` | ethyl acetate | `ethylacetate` | 5.9867 |
| `furan` | furan | `furan`, `furane` | 2.94 |
| `hexadecane` | n-hexadecane | `hexadecane` | 2.0402 |
| `hexane` | n-hexane | `hexane`, `n-hexane` | 1.8819 |
| `methanol` | methanol | `methanol` | 32.613 |
| `nitromethane` | nitromethane | `nitromethane` | 36.562 |
| `octanol` | 1-octanol | `octanol` | 9.8629 |
| `octanol_wet` | water-saturated 1-octanol | `woctanol`, `octanol(wet)` | 9.8629 |
| `phenol` | phenol | `phenol` | 12.4 |
| `toluene` | toluene | `toluene` | 2.3741 |
| `thf` | tetrahydrofuran | `thf`, `tetrahydrofuran` | 7.4257 |
| `water` | water | `water`, `h2o` | 78.5 |

Water-saturated 1-octanol has no measured permittivity; that of dry 1-octanol
stands in. Phenol's is that of the supercooled liquid at 303 K.

## Parameter files

A set is a JSON object, version 4 of alpb-ff's `alpb-ff/parameters` format.
Unknown, missing and repeated fields are errors. Files of version 3, which
held values per atom type, are rejected as such.

```json
{
  "format": "alpb-ff/parameters",
  "version": 4,
  "name": "example",
  "solvent": "water",
  "charge_model": "kekule.gasteiger",
  "provenance": {"created": "2026-12-20", "method": "literature", "sources": ["..."]},
  "globals": {
    "solvent_dielectric": 78.5, "alpb_alpha": 0.571412, "p16_zeta": 1.028,
    "obc": [1.0, 0.8, 4.85], "born_scale": 1.0, "born_offset_nm": 0.009,
    "probe_radius_nm": 0.14, "sasa_smoothing_nm": 0.03, "lebedev_points": 194,
    "energy_shift_kj_per_mol": 0.0
  },
  "elements": {
    "C": {"born_radius_nm": 0.145515, "descreening": 0.72, "sasa_radius_nm": 0.145515,
          "surface_tension_kj_per_mol_nm2": 2.25936, "hbond_strength_kj_per_mol_e2": 0.0},
    "H": {"born_radius_nm": 0.109115, "descreening": 0.85, "sasa_radius_nm": 0.109115,
          "surface_tension_kj_per_mol_nm2": 2.25936, "hbond_strength_kj_per_mol_e2": 0.0}
  }
}
```

`solvent` names the solvent, for the bundled sets by its identifier above;
any other text is accepted for a set read from a file, and only
`solvent_dielectric` enters the model. `charge_model` is the name of the
model in the charges' `ChargeOrigin`, such as `kekule.gasteiger`. NAGL models
share one name, so a set for one of them gives its model file without `.pt`,
such as `openff-gnn-am1bcc-1.0.0`. The keys of `elements` are element symbols
with their usual capitals, such as `Cl`; each element has all five values
and may have a `source`. The set may have a `description`, `provenance` may
have a `parent` and `notes`, and `energy_shift_kj_per_mol` is 0 when absent.
A set whose `provenance.method` is `fit` is fitted (`AlpbSetStatus::Fitted`);
any other is not.

| Value | Symbol | Range |
| --- | --- | --- |
| `solvent_dielectric` | `eps` | 1 to 10000 |
| `alpb_alpha` | `alpha` | 0 to 10 |
| `p16_zeta` | `zeta` | above 0, to 100 |
| `obc` | `alpha_o`, `beta_o`, `gamma_o` | 0 to 100; -100 to 100 and at most `2 sqrt(alpha_o gamma_o)`; 0 to 100 |
| `born_scale` | `c` | 0.1 to 10 |
| `born_offset_nm` | `o` | 0.0001 to 1 |
| `probe_radius_nm` | `p` | 0 to 1 |
| `sasa_smoothing_nm` | `w` | 0.001 to 1 |
| `lebedev_points` | | 110, 194, 230, 302 or 590 |
| `energy_shift_kj_per_mol` | `E_shift` | -10000 to 10000 |
| `born_radius_nm` | `R_i` | `o + 0.001` to 1 |
| `descreening` | `s_i` | 0 to 100 |
| `sasa_radius_nm` | `rho_i` | above 0 and at least `w + 0.001 - p`, to 1 |
| `surface_tension_kj_per_mol_nm2` | `gamma_i` | -1000 to 1000 |
| `hbond_strength_kj_per_mol_e2` | `h_i` | -10000 to 10000 |

Within these ranges, energies and gradients are finite for all distinct atoms at
molecular distances.

## Bundled sets

The crate ships one set per solvent and charge model, 50 in all, as
`data/parameters/<charges>/<solvent>.json`, where `<charges>` is `ash`
(`AlpbChargeModel::Ash`, `openff-gnn-am1bcc-1.0.0`) or `gasteiger`
(`AlpbChargeModel::Gasteiger`, `kekule.gasteiger`). The `.license` file
beside each names its license and the data it was fitted to;
`AlpbParameters::license` returns it.

The sets are alpb-ff's fitted sets (its commit c670ad9; fit runs of
2026-12-21 and 2026-12-22, `docs/REPORT.md` of alpb-ff). Each is fitted to
data in its own solvent:

- In every solvent with SolProp v1.2 data: its measured and COSMO-RS
  solvation free energies.
- For DMSO, acetonitrile, methanol, DMF and ethanol, also ion solvation free
  energies (DISSOLVE, DISSOLVE2-ANIONS). Outside water these ions are almost
  all anions. In DMF and ethanol the data sit on DISSOLVE2-ANIONS' own
  proton scale, which has no outside reference, so the absolute solvation
  of anions there is not validated.
- In water: measured and COSMO-RS values, FreeSolv, single-ion data
  (IonSolv-Aq, DISSOLVE, DISSOLVE2-ANIONS) and the explicit-water mean
  solvent forces of Katzberger and Riniker 2024.
- Benzaldehyde, furan, phenol and water-saturated octanol have no such
  data. Their sets are fitted to GFN2-xTB/ALPB values that alpb-ff computed
  with tblite for the solutes of 1-octanol, so they follow xtb's model, not
  experiment.

The water sets are licensed CC BY-SA 4.0, the other 48 CC BY 4.0.

Mean absolute errors on held-out test molecules, in kJ/mol:

| test set | Ash | Gasteiger |
|---|---|---|
| measured, per solvent (4 to 213 molecules) | 1.3 to 5.7 | 1.4 to 6.0 |
| COSMO-RS, per solvent (300 to 382 molecules) | 2.2 to 6.2 | 2.1 to 8.2 |
| water: FreeSolv (128) | 4.5 | 6.6 |
| water: FlexiSol ensembles (290) | 8.6 | 10.3 |
| ions, water (764) | 22 | 28 |
| ions, DMSO, acetonitrile, methanol | 15 to 23 | 19 to 23 |
| sets fitted to xtb, against xtb (380 each) | 2.0 to 4.1 | 2.4 to 6.0 |

- GFN2-xTB/ALPB itself has larger errors on the same molecules (water,
  measured: 8.0).
- In water the relative RMSE of the mean solvent forces is 0.53 with Ash
  charges and 0.89 with Gasteiger charges (1 for zero forces).
- Use charges of the set's own model: charges of one model with the set of
  another are much worse.

`tools/install_parameters.py` installs new sets from alpb-ff. From the
repository root, the final sets (`params/<charges>/<solvent>.json` of alpb-ff)
are installed with

```text
python crates/kekule-alpb/tools/install_parameters.py <alpb-ff>/params --require-all
```

It copies the files, checks their format, solvent and charge model, writes
each `.license` file from the data sources the set's provenance names, and
sets the crate's `license` field to match.
