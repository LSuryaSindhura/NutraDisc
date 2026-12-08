
from pathlib import Path
from pdbfixer import PDBFixer
from openmm.app import PDBFile
import subprocess
import sys

BASE_DIR = Path(__file__).resolve().parent.parent

PROTEIN_DIR = BASE_DIR / "prepared_proteins"

TARGETS = ["IKK-beta"]


def count_metals(file_path):

    metals = []

    for line in file_path.read_text().splitlines():

        if line.startswith(("ATOM  ", "HETATM")):

            residue = line[17:20].strip()

            if residue in ["ZN", "CA", "MG", "FE"]:

                metals.append(residue)

    return sorted(metals)


def repair_protein(protein):

    print(f"\nRepairing: {protein}")

    input_file = PROTEIN_DIR / f"{protein}_clean.pdb"

    repaired_file = PROTEIN_DIR / f"{protein}_repaired.pdb"

    metals_before = count_metals(input_file)

    fixer = PDBFixer(filename=str(input_file))

    # Identify missing residues

    fixer.findMissingResidues()

    # Do not reconstruct entire missing loops

    fixer.missingResidues = {}

    # Identify missing heavy atoms

    fixer.findMissingAtoms()

    for residue, atoms in fixer.missingAtoms.items():

        print(
            "Repairing residue:",
            residue.name,
            residue.id,
            [atom.name for atom in atoms]
        )

    # Reconstruct missing atoms

    fixer.addMissingAtoms()

    # Save repaired structure

    with open(repaired_file, "w") as file:

        PDBFile.writeFile(
            fixer.topology,
            fixer.positions,
            file,
            keepIds=True
        )

    metals_after = count_metals(repaired_file)

    if metals_before != metals_after:

        raise ValueError(
            "Metal ion counts changed during repair."
        )

    print("Metal ions preserved:", metals_after)

    print(f"Repair completed: {protein}")

    # Prepare repaired receptor using Meeko

    command = [
        sys.executable,
        "-m",
        "meeko.cli.mk_prepare_receptor",
        "--read_pdb",
        str(repaired_file),
        "-o",
        str(PROTEIN_DIR / protein),
        "-p",
        "--default_altloc=A"
    ]

    pdbqt_file = PROTEIN_DIR / f"{protein}.pdbqt"

    pdbqt_file.unlink(missing_ok=True)

    process = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=600
    )

    log_file = (
        PROTEIN_DIR / f"{protein}_repair.log"
    )

    log_file.write_text(
        process.stdout + "\n" + process.stderr,
        encoding="utf-8"
    )

    if process.returncode != 0:

        raise RuntimeError(
            f"Meeko failed. Check {log_file.name}"
        )

    if not pdbqt_file.is_file():

        raise ValueError("PDBQT file not generated")

    if pdbqt_file.stat().st_size == 0:

        raise ValueError("PDBQT file is empty")

    print(f"Prepared successfully: {protein}")


if __name__ == "__main__":

    successful = []
    failed = []

    for protein in TARGETS:

        try:

            repair_protein(protein)

            successful.append(protein)

        except Exception as error:

            print(f"Failed: {protein} - {error}")

            failed.append(protein)

    print("\n--- REPAIR SUMMARY ---")

    print("Successful:", successful)

    print("Failed:", failed)
