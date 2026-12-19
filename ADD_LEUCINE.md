# Adding the leucine zwitterion to the pipeline

Goal: run `python running/pipeline.py --molecule leucine …` end to end
(system build → equilibration → NVT production → Dynasor S(Q,ω) → D), the same
way `--molecule glycine` runs today.

Status on 2026-12-07: **not applied to the repository.** The force-field
additions in section 2 were tested on a scratch copy only (section 6). The
pipeline itself has not been run with leucine.

## 1. Why anything is needed

`LEU`, `NLEU` and `CLEU` already exist in `amber99sb-ildn.ff/aminoacids.rtp`,
but none of them describes a free amino acid:

| Residue | Meaning | Net charge |
|---|---|---|
| `LEU`  | mid-chain, bonded to a neighbour on both sides | 0 |
| `NLEU` | first residue of a chain, NH3⁺ end | +1 |
| `CLEU` | last residue of a chain, COO⁻ end | −1 |

In the GROMACS Amber ports the chain ends are separate residues, not patches.
A free amino acid is first and last at once (NH3⁺ and COO⁻ on one residue), and
no stock entry covers that. Glycine has a custom `ZGLY` for this reason;
leucine needs the equivalent `ZLEU`.

The pipeline finds a single amino acid purely by name: `prepare_system` reads
`inputs/structures/<molecule>_zw_<amber|charmm>.pdb` and hands it to
`pdb2gmx -ignh`. So the work is: one new residue in the force field, one input
structure, one line in `pipeline.py`.

## 2. Force-field changes (AMBER route)

Five files. Each change mirrors an existing `ZGLY` line.

### 2.1 `amber99sb-ildn.ff/aminoacids.rtp` — append the residue

Recipe (same as `ZGLY`): take `NLEU`, replace its `C`/`O` with the
`C`/`OC1`/`OC2` of `CLEU`, and put the leftover charge on `CA` so the total is
zero. The leftover is +0.1518 e, so `CA` goes from 0.0104 to −0.1414.

```
; Zwitterionic leucine for standalone single residue
; NLEU (NH3+) with the CLEU carboxylate; CA adjusted for total = 0
[ ZLEU ]
 [ atoms ]
     N    N3           0.10100     1
    H1    H            0.21480     2
    H2    H            0.21480     3
    H3    H            0.21480     4
    CA    CT          -0.14140     5
    HA    HP           0.10530     6
    CB    CT          -0.02440     7
   HB1    HC           0.02560     8
   HB2    HC           0.02560     9
    CG    CT           0.34210    10
    HG    HC          -0.03800    11
   CD1    CT          -0.41060    12
  HD11    HC           0.09800    13
  HD12    HC           0.09800    14
  HD13    HC           0.09800    15
   CD2    CT          -0.41040    16
  HD21    HC           0.09800    17
  HD22    HC           0.09800    18
  HD23    HC           0.09800    19
     C    C            0.83260    20
   OC1    O2          -0.81990    21
   OC2    O2          -0.81990    22
 [ bonds ]
     N    H1
     N    H2
     N    H3
     N    CA
    CA    HA
    CA    CB
    CA     C
    CB   HB1
    CB   HB2
    CB    CG
    CG    HG
    CG   CD1
    CG   CD2
   CD1  HD11
   CD1  HD12
   CD1  HD13
   CD2  HD21
   CD2  HD22
   CD2  HD23
     C   OC1
     C   OC2
 [ impropers ]
    CA   OC1     C   OC2
```

**Caveat on the charges.** Moving the whole leftover onto `CA` is an ad hoc
fix, not a fitted charge set. It is the same approximation `ZGLY` uses, so the
two solutes are treated consistently, but for published numbers the zwitterion
charges should come from a proper derivation or a literature set (and `ZGLY`
should be revisited at the same time).

### 2.2 `amber99sb-ildn.ff/aminoacids.hdb` — hydrogen building rules

Append (tab-separated; this is the `NLEU` block under a new name):

```
ZLEU	6
3	4	H	N	CA	CB
1	5	HA	CA	N	CB	C
2	6	HB	CB	CA	CG
1	5	HG	CG	CB	CD1	CD2
3	4	HD1	CD1	CG	CB
3	4	HD2	CD2	CG	CB
```

### 2.3 `amber99sb-ildn.ff/aminoacids.arn` — atom renaming

Append, next to the `ZGLY` lines:

```
  ZLEU       H               H1
  ZLEU       O               OC2
  ZLEU       OXT             OC1
```

### 2.4 `amber99sb-ildn.ff/aminoacids.r2b` — residue name mapping

```
ZLEU   ZLEU  ZLEU  ZLEU  ZLEU
```

### 2.5 `residuetypes.dat` (repository root)

```
ZLEU    Protein
```

This is what makes GROMACS name the molecule type `Protein…`, which the solute
selection `moltype Protein*` (`PEPTIDE_SELECTION`) depends on.

## 3. Input structure

Create `inputs/structures/leucine_zw_amber.pdb`: heavy atoms only, residue name
`ZLEU`, atom names `N CA C O CB CG CD1 CD2 OXT`. Hydrogens are rebuilt by
`pdb2gmx -ignh`. The heavy-atom geometry fixes the chirality, so it must be
L-leucine (S at Cα).

The structure below was generated with rdkit (already in the `squip`
environment) and is the one used in the test in section 6:

```
TITLE     Leucine zwitterion for AMBER force field (custom residue ZLEU)
ATOM      1  N   ZLEU    1       1.080  -2.099   0.512  1.00  0.00           N
ATOM      2  CA  ZLEU    1       1.301  -0.861  -0.243  1.00  0.00           C
ATOM      3  C   ZLEU    1       2.030   0.188   0.561  1.00  0.00           C
ATOM      4  O   ZLEU    1       1.982   0.189   1.821  1.00  0.00           O
ATOM      5  CB  ZLEU    1      -0.015  -0.341  -0.877  1.00  0.00           C
ATOM      6  CG  ZLEU    1      -0.895   0.606  -0.017  1.00  0.00           C
ATOM      7  CD1 ZLEU    1      -1.481  -0.087   1.222  1.00  0.00           C
ATOM      8  CD2 ZLEU    1      -2.036   1.168  -0.878  1.00  0.00           C
ATOM      9  OXT ZLEU    1       2.734   1.188  -0.102  1.00  0.00           O
TER
END
```

To regenerate it (or to make the structure for another amino acid, replacing
`"L"` and `ZLEU`):

```python
from rdkit import Chem
from rdkit.Chem import AllChem

mol = Chem.AddHs(Chem.MolFromSequence("L"))
p = AllChem.ETKDGv3(); p.randomSeed = 20261203
assert AllChem.EmbedMolecule(mol, p) == 0
AllChem.UFFOptimizeMolecule(mol)
conf = mol.GetConformer()
lines = ["TITLE     Leucine zwitterion for AMBER force field (custom residue ZLEU)"]
i = 1
for a in mol.GetAtoms():
    ri = a.GetPDBResidueInfo()
    if a.GetSymbol() == "H" or ri is None:
        continue
    x = conf.GetAtomPosition(a.GetIdx()); name = ri.GetName().strip()
    lines.append(f"ATOM  {i:5d}  {name:<3s} ZLEU    1    "
                 f"{x.x:8.3f}{x.y:8.3f}{x.z:8.3f}  1.00  0.00          {a.GetSymbol():>2s}")
    i += 1
open("inputs/structures/leucine_zw_amber.pdb", "w").write("\n".join(lines) + "\nTER\nEND\n")
```

## 4. Pipeline change

In `running/pipeline.py`:

```python
SUPPORTED_MOLECULES = {"glycine", "leucine"}
```

From reading `prepare_system`, nothing else there is glycine-specific: it looks
the PDB up by molecule name, and the run tag, file prefixes and plot titles all
come from `cfg.molecule`. This has not been exercised with leucine.

Things that already behave correctly for a new molecule, for reference:

- **Solute selection** `moltype Protein*` works once `ZLEU` is in
  `residuetypes.dat`.
- **Element groups for Dynasor** come from the topology elements (fallback:
  first letter of the atom name), which is right for every leucine atom name.
- **Yeh–Hummer correction** is only applied automatically for the 300 K
  glycine default. For leucine pass `--viscosity-mpa-s` and
  `--viscosity-source`, or accept an uncorrected D.

## 5. Things to watch when running

These are existing pipeline gaps, not leucine-specific, but a second molecule
makes them easy to hit:

- **Run directory and stage cache ignore `--nmol` and `--box-nm`.** The run
  directory is `<molecule>_<ff>_<water>_<T>K`, and stages 2–4 are cached on
  force field, temperature and seed only. Leucine gets its own directory by
  name, but a second leucine run with a different molecule count or box would
  reuse the first one's directory and equilibration. Use `--run-dir` for every
  variant until that is fixed.
- **Disk estimate in `--dry-run`** appeared to use a stale atom count when I
  changed the box on an existing run directory. Check it against
  box volume before trusting it.
- **Solubility.** Leucine is far less soluble in water than glycine (roughly
  0.17 M near room temperature, against about 3 M for glycine; values from
  memory, check before relying on them). 50 molecules in the default 5.4 nm
  box is about 0.53 M, likely supersaturated, so aggregation during the run is
  a real possibility and would show up in the solute D. `--concentration`
  sizes the box from the molecule count instead of `--box-nm`.
- **Solute signal.** Leucine has 13 hydrogens against 5 for glycine, so at
  equal molecule count the solute share of the hydrogen signal is larger; at
  lower concentration it shrinks again.
- **Rotation.** For glycine at 350 K the hydrogen linewidth overestimated the
  translational D by about 55% because of motion relative to the centre of
  mass. Leucine is larger and has two methyl rotors, so expect this to be at
  least as strong. `running/com_spectral_check.py` gives the centre-of-mass
  comparison; its plot labels still say "glycine".

## 6. What was tested

On a scratch copy of the force field with the additions of sections 2 and 3
(GROMACS 2024.4):

| Check | Result |
|---|---|
| rdkit structure chirality | S at Cα (L-leucine) |
| `gmx pdb2gmx -ff amber99sb-ildn -water tip4pew -ignh` | completes, residue `ZLEU` recognised |
| Atoms after hydrogen building | 22 |
| Total mass | 131.174 u |
| Total charge | 0.000 e |
| `gmx grompp` in a 3 nm box | no errors, no missing parameters |
| Steepest-descent minimisation | runs, maximum force 27 kJ/mol/nm |

Not tested: solvation, equilibration, production, Dynasor or the analysis with
leucine; the CHARMM route; anything under TaskBlaster.

## 7. Suggested order

1. Apply sections 2–4.
2. `python running/pipeline.py --molecule leucine --temperature 350 --dry-run`
   and check the plan, box and disk estimate.
3. Short end-to-end check, for example
   `--prod-ns 1 --run-dir running/runs/leucine_test`, and confirm every stage
   and both hard gates pass.
4. Look at the trajectory for aggregation before committing to a long run.
5. Production run, then
   `--selection "moltype Protein*"` on the same run directory for the solute
   analysis (copy `07_analyze_results/` aside first; the second analysis
   overwrites it).

## 8. CHARMM route

CHARMM27 applies terminal patches to standard residue names, so no custom
residue is needed there: the glycine input for CHARMM uses plain `GLY`. For
leucine that would mean only a `leucine_zw_charmm.pdb` with residue name `LEU`.
Whether `pdb2gmx` then picks zwitterionic termini for a single residue without
prompting has not been checked.
