# Drude polarizable QM/MM with CHARMM or XML files

Two single-point examples of `QMMMTheory` with `embedding="drude"`: the MM region is
described by the polarizable CHARMM Drude force field, and its Drude particles are
relaxed in the field of the QM density until QM and MM polarize each other
self-consistently.

| Script | QM region | MM region | QM-MM bond |
| --- | --- | --- | --- |
| `NMA_water.py` | N-methylacetamide | 203 SWM4-NDP waters | none |
| `peptide_water.py` | Ser side chain of Ace-Ala-Ser-Ala-NHMe | rest of the peptide, 178 SWM4-NDP waters | CA-CB, hydrogen link atom |

These two scripts read the force field from CHARMM files and the topology from a PSF-file.
`NMA_water_xml.py` and `peptide_water_xml.py` are the same two systems with an OpenMM
XML force field (`charmm_polar_2023.xml`, which comes with OpenMM) and a PDBx/mmCIF file.

## Run

The scripts need OpenMM and PySCF. Run them inside this directory:

```sh
python NMA_water.py
python peptide_water.py
python NMA_water_xml.py
python peptide_water_xml.py
```

Other QM theories in ASH that support point charges and their gradient, such as
`xTBTheory`, can be used instead of `PySCFTheory`.

## Setting up your own system

With CHARMM files:

- **PSF-file:** it has to contain the Drude particles and lone pairs, i.e. be generated
  with the Drude option (in CHARMM: `generate ... drude`).
- **Force field:** give the CHARMM stream files as a list to both `charmmtopfile` and
  `charmmprmfile`, main file first, and use `use_parmed=False`.
- **Coordinates:** all particles, in the order of the PSF-file. In the XYZ-files here the
  Drude particles, lone pairs and water M-sites are called `M`. ASH prints a warning that
  these have no mass, which is fine.

With XML files:

- **Force field:** an XML-file that defines a `DrudeForce`, such as `charmm_polar_2023.xml`.
- **Coordinates:** the PDBx/mmCIF file has to contain the Drude particles and lone pairs.
  OpenMM can add them to the real atoms: `modeller.addExtraParticles(forcefield)`.
- **Bonds:** OpenMM does not find the bonds of non-standard residues by itself, so they have
  to be in the file. This is why the capped alanines are called `AL1` and `AL2` here.

In both cases:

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

The XML versions (`*_xml.py`) give the same energies to about 1e-5 Eh, as the coordinates in the
PDBx/mmCIF files have fewer decimals.

The CHARMM values are from CHARMM 48b2 and its Q-Chem interface, with PySCF behind the
interface so that the QM method is identical.

## Files

`toppar_drude_main_protein_2023a.str` and `toppar_drude_model_2023a.str` are unmodified
files from the 2023 release of the CHARMM Drude force field (MacKerell group). Newer
versions and other molecule types are available from the
[MacKerell lab](https://mackerell.umaryland.edu/charmm_drude_ff.shtml).
