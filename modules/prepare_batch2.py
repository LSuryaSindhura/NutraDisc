
import json
import subprocess
import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_DIR = BASE_DIR / "proteins"
OUTPUT_DIR = BASE_DIR / "prepared_proteins"


TARGETS = {
    "MD-2": {
        "pdb_id": "2E59",
        "chains": ["A"],
        "ligand_chain": "A",
        "ligand_name": ["LP4", "LP5"],
        "ligand_residue": ["501", "601"],
        "metals": [],
        "modified_residues": []
    }
}



def prepare_receptor(protein, settings):

    print(f"\nPreparing: {protein}")

    input_file = INPUT_DIR / f"{protein}.pdb"

    clean_file = OUTPUT_DIR / f"{protein}_clean.pdb"

    reference_file = (
        OUTPUT_DIR / f"{protein}_reference.pdb"
    )

    config_file = (
        OUTPUT_DIR / f"{protein}_config.json"
    )

    pdbqt_file = OUTPUT_DIR / f"{protein}.pdbqt"

    protein_atoms = []
    reference_atoms = []
    coordinates = []

    metal_count = 0

    for line in input_file.read_text().splitlines():

        record = line[:6].strip()

        if record == "ENDMDL":
            break

        if record not in ["ATOM", "HETATM"]:
            continue

        residue = line[17:20].strip()
        chain = line[21:22].strip()
        residue_id = line[22:26].strip()
        altloc = line[16:17].strip()
        element = line[76:78].strip().upper()

        # Extract reference ligand

        is_reference = (
            chain == settings["ligand_chain"]
            and residue in settings["ligand_name"]
            and residue_id in settings["ligand_residue"]
        )

        if is_reference:

            if altloc in ["", "A"]:

                reference_atoms.append(line)

                if element not in ["H", "D"]:

                    coordinates.append([
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54])
                    ])

            continue

        # Keep selected protein chains

        if chain not in settings["chains"]:
            continue

        if record == "ATOM":

            protein_atoms.append(line)

        elif residue in settings["metals"]:

            protein_atoms.append(line)
            metal_count += 1

        elif residue in settings["modified_residues"]:

            protein_atoms.append(line)

    if not protein_atoms:

        raise ValueError("Protein atoms not found")

    if not coordinates:

        raise ValueError("Reference ligand not found")

    if settings["metals"] and metal_count == 0:

        raise ValueError("Expected metals missing")

    clean_file.write_text(
        "\n".join(protein_atoms) + "\nEND\n"
    )

    reference_file.write_text(
        "\n".join(reference_atoms) + "\nEND\n"
    )

    config = {
        "protein": protein,
        "pdb_id": settings["pdb_id"],
        "chains": settings["chains"],
        "reference_ligand": (
            settings["ligand_name"] or "Peptide"
        )
    }

    for index, axis in enumerate(["x", "y", "z"]):

        values = [
            point[index] for point in coordinates
        ]

        minimum = min(values)
        maximum = max(values)

        config[f"center_{axis}"] = round(
            (minimum + maximum) / 2, 3
        )

        config[f"size_{axis}"] = round(
            max(22, maximum - minimum + 12), 3
        )

    config_file.write_text(
        json.dumps(config, indent=4)
    )

    command = [
        sys.executable,
        "-m",
        "meeko.cli.mk_prepare_receptor",
        "--read_pdb",
        str(clean_file),
        "-o",
        str(OUTPUT_DIR / protein),
        "-p",
        "--default_altloc=A"
    ]

    pdbqt_file.unlink(missing_ok=True)

    process = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=600
    )

    log_file = (
        OUTPUT_DIR / f"{protein}_preparation.log"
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

    print("Metal atoms retained:", metal_count)
    print("Grid configuration:", config)

    print(f"Prepared successfully: {protein}")


if __name__ == "__main__":

    successful = []
    failed = []

    for protein, settings in TARGETS.items():

        try:

            prepare_receptor(protein, settings)

            successful.append(protein)

        except Exception as error:

            print(f"Failed: {protein} - {error}")

            failed.append(protein)

    print("\n--- BATCH 2 SUMMARY ---")

    print("Successful:", successful)

    print("Failed:", failed)
