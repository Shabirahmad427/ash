# Drude polarizable QM/MM with CHARMM files

Two single-point examples of `QMMMTheory` with `embedding="drude"`: the MM region is
described by the polarizable CHARMM Drude force field, and its Drude particles are
relaxed in the field of the QM density until QM and MM polarize each other
self-consistently.

| Script | QM region | MM region | QM-MM bond |
| --- | --- | --- | --- |
| `NMA_water.py` | N-methylacetamide | 203 SWM4-NDP waters | none |
| `peptide_water.py` | Ser side chain of Ace-Ala-Ser-Ala-NHMe | rest of the peptide, 178 SWM4-NDP waters | CA-CB, hydrogen link atom |

## Run

The scripts need OpenMM and PySCF. Run them inside this directory:

```sh
python NMA_water.py
python peptide_water.py
```

Other QM theories in ASH that support point charges and their gradient, such as
`xTBTheory`, can be used instead of `PySCFTheory`.

## Setting up your own system

- **PSF-file:** it has to contain the Drude particles and lone pairs, i.e. be generated
  with the Drude option (in CHARMM: `generate ... drude`).
- **Force field:** give the CHARMM stream files as a list to both `charmmtopfile` and
  `charmmprmfile`, main file first, and use `use_parmed=False`.
- **Coordinates:** all particles, in the order of the PSF-file. In the XYZ-files here the
  Drude particles, lone pairs and water M-sites are called `M`. ASH prints a warning that
  these have no mass, which is fine.
- **QM region:** `qmatoms` should only contain real atoms. ASH removes the Drude particles
  and lone pairs that belong to QM atoms.
- **Constraints:** use `autoconstraints=None` and `rigidwater=False`.
- **Convergence:** `drude_scf_tolerance` is the largest gradient allowed on a Drude particle
  (Eh/Bohr) and `drude_scf_maxiter` the maximum number of iterations. Each iteration is one
  QM energy+gradient calculation.

## Expected results

| | `NMA_water.py` | `peptide_water.py` |
| --- | --- | --- |
| QM/MM energy (Eh) | -251.560128 | -117.976792 |
| QM energy, including QM-MM electrostatics (Eh) | -248.502419 | -115.714782 |
| Same QM energy from CHARMM (Eh) | -248.502419 | -115.714782 |
| Relaxed Drude particles | 203 | 197 |
| Drude iterations | 4 | 10 |
| Run time on 4 cores | about 1 min | about 0.5 min |

The CHARMM values are from CHARMM 48b2 and its Q-Chem interface, with PySCF behind the
interface so that the QM method is identical.

## Files

`toppar_drude_main_protein_2023a.str` and `toppar_drude_model_2023a.str` are unmodified
files from the 2023 release of the CHARMM Drude force field (MacKerell group). Newer
versions and other molecule types are available from the
[MacKerell lab](https://mackerell.umaryland.edu/charmm_drude_ff.shtml).
