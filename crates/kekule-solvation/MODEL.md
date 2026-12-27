# The ALPB water model of alpb-ff and kekule-solvation

This document is normative. Two independent implementations follow it: the
PyTorch code of the `alpb-ff` repository, which fits and validates the
parameters, and the Rust crate `kekule-solvation`, which uses them. Both repositories
hold this file, word for word. Changing an equation or a typing rule invalidates
the parameters.

`W(x)` is the free energy of moving a solute at fixed coordinates `x` from vacuum
into water, 1 mol/L in both phases. Units are nm, kJ/mol and e throughout, in
double precision. Atoms are indexed by `i` and `j`, `x_i` is a position, `q_i` a
partial charge and `r` the distance of a pair. `W` is not defined when two atoms
coincide.

## Energy

```text
W = E_GB + E_shape + E_ST + E_CS + E_shift
```

| Component key | Term |
| --- | --- |
| `alpb.generalized_born` | `E_GB`, screening and self energy of the charges |
| `alpb.shape` | `E_shape`, the ALPB correction for shape and net charge |
| `alpb.surface_tension` | `E_ST` |
| `alpb.charge_surface` | `E_CS` |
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
solvent, and `Q` the sum of the partial charges. The sums include bonded pairs and, as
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
V = sum_i R_i^3,   m = sum_i R_i^3 x_i / V,   v_i = x_i - m
I = sum_i R_i^3 [(|v_i|^2 + (2/5) R_i^2) 1 - v_i v_i^T]
A = sqrt(det(I)^(1/3) / ((2/5) V))
```

### Surface

Each atom has a sphere of radius `P_i = rho_i + p`, the surface radius plus the
probe. Its area is sampled at the 194 points `n_k` of the Lebedev grid of degree 23,
with positive weights `w_k` that sum to 1. The switch of half-width `w` makes it smooth:

```text
s(u) = 1/2 + 3u/(4w) - u^3/(4w^3)   for |u| < w;  0 below, 1 above
A_i  = 4 pi (P_i^2 + w^2/5) sum_k w_k prod_{j != i} s(|x_i + P_i n_k - x_j| - P_j)
E_ST = sum_i gamma_i A_i
E_CS = sum_i chi_i q_i^2 A_i / (4 pi P_i^2)
```

`E_CS` has the form of xTB's hydrogen-bond correction. Here it is an empirical
correction to the Born energy of exposed charges: `chi_i` may have either sign, and
the fits make it unfavourable for hydrogen-bond acceptors.

### Examples

With `eps = 78.5`, `alpha = 0.571412`, `zeta = 1.028`, `c = 1`, `o = 0.009`,
`(alpha_o, beta_o, gamma_o) = (1, 0.8, 4.85)`, `R = 0.2` and `s = 0.8`:

| Solute | `E_GB` | `E_shape` | `dE/dr` |
| --- | --- | --- | --- |
| One charge of -1 | -356.477350550 | -2.47807823210 | |
| +1 and -1, 1 nm apart | -576.872418328 | 0 | -135.307293109 |
| -1 and -1, 1 nm apart | -848.718857120 | -3.88377849616 | 136.450244248 |

An isolated sphere with `P = 0.31` and `w = 0.03` has the area 1.20989016275.

### Properties

- All pairs count; there is no cutoff. The cost grows with the square of the
  number of atoms.
- Energy and gradient are continuous for distinct atoms. Second derivatives jump
  where a branch of `g_ij` or of the switch begins.
- The energy does not change under translation or a permutation of atoms.
  The electrostatic terms do not change under rotation either. The surface term
  does slightly, because the grid keeps its orientation: for the Ash set
  and molecules of 12 to 32 atoms, by less than 0.05 kJ/mol (standard deviation).
- `E_shift` is added once per solute. It cancels between conformations, but not
  between a complex and its parts.

## Atom types

Types follow from elements, bonds, formal charges and aromaticity; nothing is
assigned by hand. Aromatic bonds are those of the MDL model as RDKit and Kekule
implement it: rings and fused ring systems of C and N in which every atom gives one
electron from a double bond in the ring, `4n + 2` in total over at least six atoms. The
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
  both of a nitro group `O.minus.zw`, whichever of the two carries the charge.
- Atoms other than H and N with a formal charge of exactly +1 or -1 get `.plus`
  or `.minus` at the end of their type, unless it has one already: `C.minus`,
  `O.plus`, `S.minus`, `Cl.minus`.
- A hydrogen bonded to a C, N, O or S whose type contains `.plus` or `.minus`
  takes that part and what follows: `H.N.plus`, `H.N.minus.am`,
  `H.O.minus.loc`.

No other resonance is recognized, so types and energy can depend on which form of a
delocalized ion is drawn. Moving the charge of an amide anion from N to O changes the
energy by 4 to 11 kJ/mol; equivalent nitrogens of an azole anion get different
types. Draw amide-like anions with the charge on N, as most of the fitted ones are.

A parameter set need not know every type. An atom without an entry for its type
takes the entry of the shortened form: `H.N.plus`, then `H.N`, then `H`. An atom
without any is an error.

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

A set is a JSON object. Unknown, missing and repeated fields are errors.

```json
{
  "format": "alpb-ff/parameters",
  "version": 5,
  "name": "example",
  "charge_model": "openff-gnn-am1bcc-1.0.0",
  "provenance": {"created": "2026-12-23", "method": "literature", "sources": ["..."]},
  "globals": {
    "solvent_dielectric": 78.5, "alpb_alpha": 0.571412, "p16_zeta": 1.028,
    "obc": [1.0, 0.8, 4.85], "born_scale": 1.0, "born_offset_nm": 0.009,
    "probe_radius_nm": 0.14, "sasa_smoothing_nm": 0.03,
    "energy_shift_kj_per_mol": 0.0
  },
  "types": {
    "O": {"born_radius_nm": 0.15, "descreening": 0.85, "sasa_radius_nm": 0.152,
          "surface_tension_kj_per_mol_nm2": 2.3, "charge_surface_kj_per_mol_e2": 0.0}
  }
}
```

`charge_model` names the partial charges the set is for: the model ID in kekule's
`ChargeOrigin`, which for a NAGL model is its file name without `.pt`, or the
origin's model name if it has no ID. The set
may have a `description`, and `provenance` a `parent` and `notes`. A type is an
element symbol with any qualifiers of letters and digits after dots; one that no
rule above gives is never used.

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
| `energy_shift_kj_per_mol` | `E_shift` | -10000 to 10000 |
| `born_radius_nm` | `R_i` | `o + 0.001` to 1 |
| `descreening` | `s_i` | 0 to 100 |
| `sasa_radius_nm` | `rho_i` | `w + 0.001 - p`, but at least 0, to 1 |
| `surface_tension_kj_per_mol_nm2` | `gamma_i` | -1000 to 1000 |
| `charge_surface_kj_per_mol_e2` | `chi_i` | -10000 to 10000 |

Within these ranges, energies and gradients are finite for all distinct atoms at
molecular distances.

## Reference values

`golden.json` holds molecules and ions that use every entry of the shipped sets that
a fit has changed, each with its graph, Ash charges and one geometry, and the types,
energies and gradient that the PyTorch implementation gives with the Ash set.
`golden-eeq-graph.json` holds, for the same molecules, the EEQ-graph charges and the
energies and gradient with the EEQ-graph set. The Rust
implementation must reproduce the types exactly, and the energies and the gradient
to a relative difference of 1e-10 (absolute below 1).
