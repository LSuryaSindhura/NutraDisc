
from pathlib import Path
import subprocess
import sys
import gemmi

BASE = Path(__file__).resolve().parent.parent

PROTEINS = BASE / "proteins"
STAGING = BASE / "preparation_staging"

STAGING.mkdir(exist_ok=True)

remaining = [
    "SIRT1",
    "TNF-alpha",
    "STAT3",
    "IL-6",
    "IKK-beta",
    "HIF-1alpha",
    "MMP-19",
    "SOX9",
    "NLRP3",
    "COL2A1",
    "ACAN"
]

success = []
failed = []

for protein in remaining:

    print(f"\nPreparing {protein}...")

    try:

        raw = PROTEINS / f"{protein}.pdb"

        if not raw.exists():
            raw = PROTEINS / f"{protein}.cif"

        if not raw.exists():
            raise FileNotFoundError(protein)

        structure = gemmi.read_structure(str(raw))

        structure.remove_waters()
        structure.remove_alternative_conformations()

        clean = STAGING / f"{protein}_clean.pdb"

        structure.write_pdb(str(clean))

        output = STAGING / f"{protein}.pdbqt"

        output.unlink(missing_ok=True)

        command = [
            sys.executable,
            "-m",
            "meeko.cli.mk_prepare_receptor",
            "--read_pdb",
            str(clean),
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

        log = STAGING / f"{protein}_log.txt"

        log.write_text(
            result.stdout + "\n" + result.stderr,
            encoding="utf-8"
        )

        if result.returncode == 0 and output.exists():
            success.append(protein)
            print(f"SUCCESS: {protein}")
        else:
            failed.append(protein)
            print(f"FAILED: {protein}")

    except Exception as error:

        failed.append(protein)
        print(f"ERROR: {protein}: {error}")

print("\n========== SUMMARY ==========")

print("Successful:", success)
print("Failed:", failed)

print(f"Prepared: {len(success)}/11")
