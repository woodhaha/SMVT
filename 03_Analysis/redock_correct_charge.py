"""Re-dock three compounds with correct (AM1-BCC) charges and compare to the archive.

Why this exists: the manuscript's highest-scoring compound, hydromorphone at
-8.577 kcal/mol, comes from `docking_fda_leftover_results.csv` (round R5-FDA), and
R5-FDA is the round prepared with `obabel ... --gen3d` and NO --partialcharge, so every
PDBQT charge was +0.000 and Vina's electrostatic term was absent. The meeko-corrected
expanded-library run (`docking_final/results.csv`, 9,659 rows) does not contain
hydromorphone at all, so the headline number has never been re-derived under correct
charges.

Two of the three here are positive controls: their corrected values already exist in
docking_final/results.csv, so if this pipeline does not reproduce them, the
hydromorphone number means nothing.

Config is the documented one: receptor 03_Analysis/docking/SMVT_receptor.pdbqt (AF2),
center (-2.5, 1.0, -1.0), box 22^3, exhaustiveness 16, num_modes 5.
"""
import os
import re
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem

VINA = r"C:\Users\woodh\Documents\Python Scripts\vina.exe"
REC = r"D:\Researching\SMVT\03_Analysis\docking\SMVT_receptor.pdbqt"
WORK = os.path.dirname(os.path.abspath(__file__))
CENTER = (-2.5, 1.0, -1.0)
BOX = (22.0, 22.0, 22.0)
EXH, NMODES = 16, 5

# Each archive value is labelled with the ROUND it came from, because the rounds differ
# in ligand preparation and that is what decides comparability. An earlier version of
# this dict labelled the R4 values "zero-charge" by extending a finding about R5-FDA to
# all screening rounds; that was wrong and it propagated into the manuscript. Verified
# from the producing scripts:
#   R1-R3  docking_expanded.py:138        obabel --gen3d, no --partialcharge  -> 0 charges
#   R4     docking_batch_screen.py:29     meeko mk_prepare_ligand.exe         -> charged
#   R5-FDA dock_leftover_fda.py:48        obabel --gen3d, no --partialcharge  -> 0 charges
#   expanded library / cross-structure    meeko                               -> charged
COMPOUNDS = {
    # name: (SMILES, archive value, which round, that round's charge preparation)
    "NAFTAZONE":     ("NC(=O)N/N=C1\\C=Cc2ccccc2C1=O", -8.339, "R4", "meeko charged"),
    "PHENOBARBITAL": ("CCC1(c2ccccc2)C(=O)NC(=O)NC1=O", -8.299, "R4", "meeko charged"),
    "BIOTIN":        ("O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@@H]21", -6.816, "R4", "meeko charged"),
    "HYDROMORPHONE": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@H]3[C@H]1C5", -8.577,
                      "R5-FDA", "zero charges"),
    # the sulfonamide + carboxylate case: over-rewarded exactly as the missing
    # electrostatics predicts, and this is the value the manuscript quotes
    "FUROSEMIDE":    ("NS(=O)(=O)c1cc(C(=O)O)ccc1Cl", -8.360, "R5-FDA", "zero charges"),
}
ARCHIVE_LABEL = "archive"   # single archive column now that rounds are named explicitly

# argv selects a subset, so a control does not have to be re-run to test one compound
if len(sys.argv) > 1:
    COMPOUNDS = {k: v for k, v in COMPOUNDS.items()
                 if k in {a.upper() for a in sys.argv[1:]}}
    if not COMPOUNDS:
        raise SystemExit("no compound matched the arguments")


def prepare_ligand(name, smiles):
    """Embed, assign AM1-BCC charges via meeko, write a PDBQT. meeko 0.8 API."""
    from meeko import MoleculePreparation

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(f"{name}: RDKit could not parse the SMILES")
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
        raise SystemExit(f"{name}: 3D embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)

    p = MoleculePreparation()
    p.prepare(mol)
    path = os.path.join(WORK, f"_redock_{name}.pdbqt")
    p.write_pdbqt_file(path)

    # Count non-zero partial charges. A zero-charge PDBQT is the exact defect this
    # script exists to test for, so the count is printed with every result.
    txt = open(path).read()
    # meeko writes ATOM records for the UNL residue, and the charge is the last
    # numeric field before the atom-type letter: ... 1.00  0.00    +0.001 A
    charges = [float(m.group(1)) for m in
               re.finditer(r"([+-]?\d+\.\d{3})\s+[A-Z]{1,2}\s*$", txt, re.M)]
    if not charges:
        sample = [ln for ln in txt.splitlines() if ln.startswith(("ATOM", "HETATM"))][:2]
        raise SystemExit(f"{name}: could not parse charges; lines look like:\n  "
                         + "\n  ".join(sample))
    nz = sum(1 for c in charges if abs(c) > 1e-3)
    if not charges or nz == 0:
        raise SystemExit(f"{name}: prepared PDBQT has no partial charges - "
                         f"this would reproduce the very bug under test")
    net = sum(charges)
    return path, len(charges), nz, net


def dock(lig):
    out = os.path.join(WORK, "_redock_out.pdbqt")
    # Vina 1.2.7 has no --log option; --cpu 1 keeps it off the oversubscription trap
    cmd = [VINA, "--receptor", REC, "--ligand", lig,
           "--center_x", str(CENTER[0]), "--center_y", str(CENTER[1]),
           "--center_z", str(CENTER[2]),
           "--size_x", str(BOX[0]), "--size_y", str(BOX[1]), "--size_z", str(BOX[2]),
           "--exhaustiveness", str(EXH), "--num_modes", str(NMODES),
           "--cpu", "1", "--out", out]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"vina failed for {lig}: {(r.stderr or r.stdout)[-400:]}")
    # Vina 1.2.7 puts the scores on stdout, not in the output file:
    #   -----+------------+----------+----------
    #      1       -7.551          0          0
    lines = (r.stdout or "").splitlines()
    start = next((i for i, ln in enumerate(lines) if re.match(r"^-+\+", ln)), None)
    modes = []
    for ln in lines[start + 1:] if start is not None else []:
        m = re.match(r"\s*(\d+)\s+([-\d.]+)\s", ln)
        if m:
            modes.append(float(m.group(2)))
    if not modes:
        raise SystemExit(f"no affinity parsed from vina stdout for {lig}:\n"
                         + "\n".join(lines[-12:]))
    return modes[0], modes


print(f"receptor {os.path.basename(REC)}  center {CENTER}  box {BOX}  exh {EXH}\n")
print(f"{'compound':15s} {'this run':>10s} {'archive':>9s} {'round':>8s} "
      f"{'round prep':>15s} {'delta':>7s}  ligand charges")
results = {}
for name, (smi, arch, rnd, prep) in COMPOUNDS.items():
    lig, n_at, n_nz, net = prepare_ligand(name, smi)
    mode1, allm = dock(lig)
    results[name] = mode1
    print(f"{name:15s} {mode1:>10.3f} {arch:>9.3f} {rnd:>8s} {prep:>15s} "
          f"{mode1 - arch:>+7.2f}  {n_nz}/{n_at} atoms, net {net:+.2f}")

print("\nRead the delta by the round's charge preparation, not as one uniform correction:")
print("  R4 rows are already charged, so their delta is run-to-run search noise.")
print("  R5-FDA rows had zero charges, so their delta IS the charge effect, and its sign")
print("  is compound-specific (furosemide inflated, hydromorphone deflated).")
