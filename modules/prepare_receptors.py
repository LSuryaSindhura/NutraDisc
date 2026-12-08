
import json
import subprocess
import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_DIR = BASE_DIR / "proteins"

OUTPUT_DIR = BASE_DIR / "prepared_proteins"

OUTPUT_DIR.mkdir(exist_ok=True)


TARGETS = {
    "ADAMTS-5": {
        "pdb_id": "6YJM",
        "chain": "A",
        "ligand": "OU5",
        "residue": "505",
        "metals": ["ZN", "CA"]
    },

    "IL-1beta": {
        "pdb_id": "8C3U",
        "chain": "A",
        "ligand": "T9C",
        "residue": "201",
        "metals": []
    },

    "STAT3": {
        "pdb_id": "6NJS",
        "chain": "A",
        "ligand": "KQV",
        "residue": "701",
        "metals": []
    }
}


def prepare_receptor(protein, settings):

    print(f"\nPreparing {protein}")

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

    with open(input_file, "r") as file:

        for line in file:

            record = line[:6].strip()

            if record == "ENDMDL":
                break

            if record not in ["ATOM", "HETATM"]:
                continue

            residue = line[17:20].strip()
            chain = line[21:22].strip()
            residue_id = line[22:26].strip()
            altloc = line[16:17].strip()

            if chain != settings["chain"]:
                continue

            if record == "ATOM":

                protein_atoms.append(line)

            elif residue in settings["metals"]:

                protein_atoms.append(line)
                metal_count += 1

            elif (
                residue == settings["ligand"]
                and residue_id == settings["residue"]
                and altloc in ["", "A"]
            ):

                reference_atoms.append(line)

                element = line[76:78].strip()

                if element not in ["H", "D"]:

                    coordinates.append([
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54])
                    ])

    if not protein_atoms:
        raise ValueError("Protein atoms not found")

    if not coordinates:
        raise ValueError("Reference ligand not found")

    if settings["metals"] and metal_count == 0:
        raise ValueError("Expected metal ions missing")

    clean_file.write_text(
        "".join(protein_atoms) + "END\n"
    )

    reference_file.write_text(
        "".join(reference_atoms) + "END\n"
    )

    config = {
        "protein": protein,
        "pdb_id": settings["pdb_id"],
        "chain": settings["chain"],
        "reference_ligand": settings["ligand"]
    }

    # Calculate the binding box from ligand coordinates

    for index, axis in enumerate(["x", "y", "z"]):

        values = [point[index] for point in coordinates]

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

    # Convert receptor to PDBQT using Meeko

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
        timeout=300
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
            f"Meeko preparation failed. See {log_file.name}"
        )

    if not pdbqt_file.is_file():
        raise ValueError("PDBQT file not generated")

    if pdbqt_file.stat().st_size == 0:
        raise ValueError("PDBQT file is empty")

    print("Reference ligand:", settings["ligand"])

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

    print("\n--- PREPARATION SUMMARY ---")

    print("Successful:", successful)

    print("Failed:", failed)
