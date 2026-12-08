
from pathlib import Path
import subprocess
import sys

from pdbfixer import PDBFixer
from openmm.app import PDBFile

BASE = Path(__file__).resolve().parent.parent

SOURCE = BASE / "repair_staging"
OUTPUT = BASE / "final_staging"

OUTPUT.mkdir(exist_ok=True)

proteins = [
    "TNF-alpha",
    "STAT3",
    "IKK-beta",
    "COL2A1"
]

success = []
failed = []

for protein in proteins:

    print(f"\nProcessing {protein}...", flush=True)

    try:

        source = SOURCE / f"{protein}_clean.pdb"

        fixer = PDBFixer(filename=str(source))

        fixer.findMissingResidues()
        fixer.missingResidues = {}

        fixer.findMissingAtoms()

        # Avoid adding terminal atoms in this
        # alternative preparation attempt.
        fixer.missingTerminals = {}

        fixer.addMissingAtoms(seed=42)

        repaired = OUTPUT / f"{protein}_repaired.pdb"

        with open(repaired, "w") as f:
            PDBFile.writeFile(
                fixer.topology,
                fixer.positions,
                f,
                keepIds=True
            )

        target = OUTPUT / f"{protein}.pdbqt"

        target.unlink(missing_ok=True)

        command = [
            sys.executable,
            "-m",
            "meeko.cli.mk_prepare_receptor",
            "--read_pdb",
            str(repaired),
            "--write_pdbqt",
            str(target),
            "--default_altloc",
            "A"
        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=600
        )

        log = OUTPUT / f"{protein}_log.txt"

        log.write_text(
            result.stdout + "\n" + result.stderr,
            encoding="utf-8"
        )

        if (
            result.returncode == 0
            and target.exists()
            and target.stat().st_size > 0
        ):
            success.append(protein)
            print(f"SUCCESS: {protein}")

        else:
            failed.append(protein)
            print(f"FAILED: {protein}")

    except Exception as error:

        failed.append(protein)
        print(f"ERROR: {protein}: {error}")

        (OUTPUT / f"{protein}_log.txt").write_text(
            str(error),
            encoding="utf-8"
        )

print("\n========== FINAL SUMMARY ==========")
print("Successful:", success)
print("Failed:", failed)
print(f"Prepared: {len(success)}/4")
