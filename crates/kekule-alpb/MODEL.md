# The ALPB model of kekule-alpb

Units are nm, kJ/mol and e throughout. Atoms are indexed by `i` and `j`, `x_i`
is a position and `r` the distance of a pair. The model is the one the
parameter sets were fitted with; changing an equation or a typing rule
invalidates them.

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

## Atom types

Types follow from elements, bonds, formal charges and aromaticity; nothing is
assigned by hand. Aromatic bonds are those of Kekule's MDL model, in which the
five-membered rings of pyrrole, furan, imidazole or indole are not aromatic.
An aromatic bond is neither double nor triple, and neither is a bond of an order
other than 2 or 3. For each atom, the first rule that applies decides.

| Element | Type | Rule |
| --- | --- | --- |
| H | `H.C`, `H.N`, `H.O`, `H.S` | Bonded to one atom, which is C, N, O or S |
| | `H` | Otherwise |
| C | `C.ar` | Has an aromatic bond |
| | `C` | Otherwise |
| N | `N.plus` | Formal charge +1, or shares such a charge (below) |
| | `N.minus.am` | Formal charge -1, and bonded to a C or S with a double bond to a terminal O |
| | `N.minus` | Formal charge -1 |
| | `N.sp1` | Has a triple bond |
| | `N.ar` | Has an aromatic bond |
| | `N.dbl` | Has a double bond |
| | `N.conj` | A neighbor has an aromatic, double or triple bond |
| | `N` | Otherwise |
| O | `O.minus.zw` | Terminal, carries or shares a charge -1 (below), on an atom of charge +1 |
| | `O.minus.loc` | Terminal, charge -1, on a neutral atom without another terminal O that is charged -1 or doubly bonded |
| | `O.minus` | Terminal, carries or shares a charge -1 |
| | `O.dbl.am` | Terminal, neutral, double bond to a C or S that is bonded to an N of charge -1 |
| | `O.dbl` | Terminal, double bond |
| | `O.oh` | Neutral, bonded to H |
| | `O` | Otherwise |
| Other | Symbol, such as `Cl` | |

- A nitrogen shares a positive charge when it is neutral, has no double or
  triple bond, is not a two-connected aromatic atom, and is bonded to a carbon
  that has a double or aromatic bond to another nitrogen of charge +1. All
  nitrogens of amidinium, guanidinium and imidazolium are thus `N.plus`.
- A terminal oxygen has one bond. It shares a negative charge when it is
  neutral, doubly bonded, and its neighbor has another terminal oxygen of
  charge -1. All oxygens of a carboxylate or sulfonate are thus `O.minus`, and
  both of a nitro group `O.minus.zw`, whichever way they are drawn.
- Atoms other than H and N with a formal charge of exactly +1 or -1 get `.plus`
  or `.minus` at the end of their type, unless it has one already: `C.minus`,
  `O.plus`, `S.minus`, `Cl.minus`.
- A hydrogen bonded to a C, N, O or S whose type contains `.plus` or `.minus`
  takes that part and what follows: `H.N.plus`, `H.N.minus.am`,
  `H.O.minus.loc`.

A parameter set need not know every type. Each value comes from the first entry
that has it, along the type and its shortened forms: `H.N.plus`, `H.N`, `H`.

| Molecule | Types |
| --- | --- |
| `O` | `O.oh`, `H.O` |
| `CC(=O)[O-]` | `C`, `C`, `O.minus`, `O.minus`, `H.C` |
| `CC(=O)NC` | `C`, `C`, `O.dbl`, `N.conj`, `C`, `H.N`, `H.C` |
| `C[NH3+]` | `C`, `N.plus`, `H.N.plus`, `H.C` |
| `c1ccccc1[O-]` | `C.ar`, `O.minus.loc`, `H.C` |
| `C[N+](=O)[O-]` | `C`, `N.plus`, `O.minus.zw`, `O.minus.zw`, `H.C` |
| `[nH]1cncc1` | `N.conj`, `C`, `N.dbl`, `C`, `C`, `H.N`, `H.C` |

## Parameter files

A set is a JSON object. Unknown and repeated fields are errors.

```json
{
  "format": "alpb-ff/parameters",
  "version": 3,
  "name": "example",
  "charge_model": "kekule.gasteiger",
  "provenance": {"created": "2026-12-20", "method": "literature", "sources": ["..."]},
  "globals": {
    "solvent_dielectric": 78.5, "alpb_alpha": 0.571412, "p16_zeta": 1.028,
    "obc": [1.0, 0.8, 4.85], "born_scale": 1.0, "born_offset_nm": 0.009,
    "probe_radius_nm": 0.14, "sasa_smoothing_nm": 0.03, "lebedev_points": 194,
    "energy_shift_kj_per_mol": 0.0
  },
  "types": {
    "C": {"born_radius_nm": 0.17, "descreening": 0.72, "sasa_radius_nm": 0.17,
          "surface_tension_kj_per_mol_nm2": 2.3, "hbond_strength_kj_per_mol_e2": 0.0},
    "H": {"born_radius_nm": 0.12, "descreening": 0.85, "sasa_radius_nm": 0.12,
          "surface_tension_kj_per_mol_nm2": 2.3, "hbond_strength_kj_per_mol_e2": 0.0},
    "H.N": {"born_radius_nm": 0.13}
  }
}
```

`charge_model` is the name of the model in the charges' `ChargeOrigin`, such as
`kekule.gasteiger`. NAGL models share one name, so a set for one of them gives
its model file without `.pt`, such as `openff-gnn-am1bcc-1.0.0`. The set may have
a `description`, `provenance` may have a `parent` and `notes`, and a type a
`source`. `energy_shift_kj_per_mol` is 0 when absent. A type is an element symbol
with any qualifiers of letters and digits after dots; one that no rule above
gives is never used.

| Value | Symbol | Range |
| --- | --- | --- |
| `solvent_dielectric` | `eps` | 1 to 10000 |
| `alpb_alpha` | `alpha` | 0 to 10 |
| `p16_zeta` | `zeta` | 0 to 100 |
| `obc` | `alpha_o`, `beta_o`, `gamma_o` | 0 to 100; -100 to `2 sqrt(alpha_o gamma_o)`; 0 to 100 |
| `born_scale` | `c` | 0.1 to 10 |
| `born_offset_nm` | `o` | 0.0001 to 1 |
| `probe_radius_nm` | `p` | 0 to 1 |
| `sasa_smoothing_nm` | `w` | 0.001 to 1 |
| `lebedev_points` | | 110, 194, 230, 302 or 590 |
| `energy_shift_kj_per_mol` | `E_shift` | -10000 to 10000 |
| `born_radius_nm` | `R_i` | `o + 0.001` to 1 |
| `descreening` | `s_i` | 0 to 100 |
| `sasa_radius_nm` | `rho_i` | `w + 0.001 - p`, but at least 0, to 1 |
| `surface_tension_kj_per_mol_nm2` | `gamma_i` | -1000 to 1000 |
| `hbond_strength_kj_per_mol_e2` | `h_i` | -10000 to 10000 |

Within these ranges, energies and gradients are finite for all distinct atoms at
molecular distances.

## Accuracy

Errors on molecules that the fits did not see, each set with its own charges:

| Test data | Measure | Ash | Gasteiger |
| --- | --- | --- | --- |
| FreeSolv, 128 molecules | mean absolute error, kJ/mol | 3.8 | 5.3 |
| FlexiSol, 290 drug-like molecules | mean absolute error, kJ/mol | 8.7 | 11.1 |
| Ions, 764, nearly all anions | mean absolute error, kJ/mol | 19.7 | 25.3 |
| Mean solvent forces, 1,000 molecules | relative root-mean-square error | 0.34 | 0.64 |
| Mean solvent forces, 1,000 molecules | size along the reference | 0.80 | 0.49 |

Prefer Ash charges where they are available, above all for minimization and
dynamics: with Gasteiger charges the solvent forces are about half as large as
the reference forces. Charges of one model with the set of another are much
worse. Gasteiger charges with the Ash set give 13.9, 22.6 and 51.9 kJ/mol and a
force error of 0.84.

The reference energies are experimental, except those of most anions, which are
computed. The reference forces are averages over explicit-water simulations. Ion
energies assume a hydration free energy of the proton of -265.9 kcal/mol.
