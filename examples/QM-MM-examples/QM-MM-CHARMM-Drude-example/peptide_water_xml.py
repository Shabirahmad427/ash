from ash import *

#Drude polarizable QM/MM with a covalent bond between the QM and MM regions.
#System: Ace-Ala-Ser-Ala-NHMe peptide in 178 polarizable SWM4-NDP waters.
#QM region: the serine side chain. The CA-CB bond is cut and ASH caps CB with a hydrogen link atom

numcores=4

#Coordinates and topology. The file has to contain the Drude particles and lone pairs
ciffile="./peptide_water.cif"
frag = Fragment(pdbxfile=ciffile, conncalc=False)

#Creating OpenMM object from an OpenMM XML file (built-in CHARMM Drude 2023 forcefield). It defines the DrudeForce
openmmobject = OpenMMTheory(xmlfiles=["charmm_polar_2023.xml"], pdbxfile=ciffile,
    periodic=False, autoconstraints=None, rigidwater=False)

#Creating PySCFTheory object
qmobject = PySCFTheory(scf_type="RKS", functional="B3LYP", basis="6-31G*", gridlevel=5, conv_tol=1e-11,
    densityfit=False, numcores=numcores)

#The real atoms of the serine side chain: CB, 2 HB, OG and HG. Do not include their Drude particles and lone pairs
#(45-48): ASH finds them and removes them, as QM atoms are polarized by the QM method instead
#IMPORTANT: atom indices begin at 0.
qmatoms = [34,35,36,37,38]

#Create QM/MM object. embedding="drude": the MM Drude particles are relaxed in the field of the QM density
#linkatom_simple_distance: C-H distance of the link atom in Angstrom
qmmmobject = QMMMTheory(qm_theory=qmobject, mm_theory=openmmobject, fragment=frag, qmatoms=qmatoms,
    qm_charge=0, qm_mult=1, embedding="drude", drude_scf_tolerance=1e-5,
    linkatom_simple_distance=1.09)

#Single-point energy and gradient
result = Singlepoint(theory=qmmmobject, fragment=frag, Grad=True, charge=0, mult=1)

print("Single-point QM/MM energy:", result.energy)
print("QM energy:", qmmmobject.QMenergy)
print("Number of relaxed Drude particles:", len(qmmmobject.drude_particle_indices))
print("Number of Drude iterations:", qmmmobject.drude_scf_iterations)
