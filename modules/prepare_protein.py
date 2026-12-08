
from pathlib import Path
import json

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = BASE_DIR / "proteins" / "MMP-13.pdb"

OUTPUT_DIR = BASE_DIR / "prepared_proteins"

OUTPUT_DIR.mkdir(exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "MMP-13_clean.pdb"

LIGAND_FILE = OUTPUT_DIR / "MMP-13_SP6.pdb"

CONFIG_FILE = OUTPUT_DIR / "MMP-13_config.json"

protein_atoms = []
ligand_atoms = []
coordinates = []

metal_count = 0

with open(INPUT_FILE, "r") as file:

    for line in file:

        record = line[:6].strip()
        residue = line[17:20].strip()
        chain = line[21:22].strip()

        if chain != "A":
            continue

        if record == "ATOM":

            protein_atoms.append(line)

        elif record == "HETATM":

            if residue in ["ZN", "CA"]:

                protein_atoms.append(line)

                metal_count += 1

            elif residue == "SP6":

                ligand_atoms.append(line)

                element = line[76:78].strip()

                if element != "H":

                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])

                    coordinates.append([x, y, z])

if not protein_atoms:
    raise ValueError("Protein atoms not found")

if not coordinates:
    raise ValueError("Reference ligand SP6 not found")

if metal_count == 0:
    raise ValueError("Metal ions not found")

with open(OUTPUT_FILE, "w") as file:

    file.writelines(protein_atoms)
    file.write("END\n")

with open(LIGAND_FILE, "w") as file:

    file.writelines(ligand_atoms)
    file.write("END\n")

center_x = sum(p[0] for p in coordinates) / len(coordinates)

center_y = sum(p[1] for p in coordinates) / len(coordinates)

center_z = sum(p[2] for p in coordinates) / len(coordinates)

config = {
    "protein": "MMP-13",
    "pdb_id": "2OW9",
    "chain": "A",
    "reference_ligand": "SP6",
    "center_x": round(center_x, 3),
    "center_y": round(center_y, 3),
    "center_z": round(center_z, 3),
    "size_x": 24,
    "size_y": 24,
    "size_z": 24
}

with open(CONFIG_FILE, "w") as file:

    json.dump(config, file, indent=4)

print("Protein cleaning completed")

print("Metal ions retained:", metal_count)

print("Reference ligand extracted: SP6")

print("Binding site configuration:")

print(json.dumps(config, indent=4))
