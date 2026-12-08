
from pathlib import Path
import subprocess
import sys
import gemmi

from pdbfixer import PDBFixer
from openmm.app import PDBFile

BASE = Path(__file__).resolve().parent.parent

STAGING = BASE / "preparation_staging"
REPAIRED = BASE / "repair_staging"

REPAIRED.mkdir(exist_ok=True)

proteins = [
    "SIRT1",
    "TNF-alpha",
    "STAT3",
    "IKK-beta",
    "SOX9",
    "NLRP3",
    "COL2A1",
    "ACAN"
]

success = []
failed = []

for protein in proteins:

    print(f"\nRepairing {protein}...", flush=True)

    try:

        source = STAGING / f"{protein}_clean.pdb"

        if not source.exists():
            raise FileNotFoundError(source)

        structure = gemmi.read_structure(str(source))

        structure.remove_waters()
        structure.remove_alternative_conformations()

        # Remove selected incompatible components
        # for exploratory candidate preparation

        for model in structure:
            for chain in model:
                for i in range(len(chain) - 1, -1, -1):

                    residue = chain[i]

                    if protein == "NLRP3":
                        if residue.seqid.num == 701:
                            del chain[i]

                    elif protein == "IKK-beta":
                        if residue.name == "KSA":
                            del chain[i]

                    elif protein == "ACAN":
                        if residue.name in {
                            "NAG", "BDP", "GCD"
                        }:
                            del chain[i]

        clean = REPAIRED / f"{protein}_clean.pdb"

        structure.write_pdb(str(clean))

        fixer = PDBFixer(filename=str(clean))

        fixer.findMissingResidues()

        # Avoid constructing entire missing loops
        fixer.missingResidues = {}

        fixer.findMissingAtoms()

        fixer.addMissingAtoms()

        repaired = REPAIRED / f"{protein}_repaired.pdb"

        with open(repaired, "w") as file:
            PDBFile.writeFile(
                fixer.topology,
                fixer.positions,
                file,
                keepIds=True
            )

        output = REPAIRED / f"{protein}.pdbqt"

        output.unlink(missing_ok=True)

        command = [
            sys.executable,
            "-m",
            "meeko.cli.mk_prepare_receptor",
            "--read_pdb",
            str(repaired),
            "--write_pdbqt",
            str(output),
            "--default_altloc",
            "A"
        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=600
        )

        log = REPAIRED / f"{protein}_log.txt"

        log.write_text(
            result.stdout + "\n" + result.stderr,
            encoding="utf-8"
        )

        if (
            result.returncode == 0
            and output.exists()
            and output.stat().st_size > 0
        ):
            success.append(protein)
            print(f"SUCCESS: {protein}")
        else:
            failed.append(protein)
            print(f"FAILED: {protein}")

    except Exception as error:

        failed.append(protein)

        print(f"ERROR: {protein}: {error}")

        log = REPAIRED / f"{protein}_log.txt"

        log.write_text(
            str(error),
            encoding="utf-8"
        )

print("\n========== REPAIR SUMMARY ==========")

print("Successful:", success)
print("Failed:", failed)

print(f"Repaired candidates: {len(success)}/8")
