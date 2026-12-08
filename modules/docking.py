import platform
import subprocess
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

if platform.system() == "Windows":
    VINA_PATH = BASE_DIR / "tools" / "vina.exe"
else:
    VINA_PATH = BASE_DIR / "tools" / "vina"

PROTEIN_DIR = BASE_DIR / "prepared_proteins"

LIGAND_DIR = BASE_DIR / "prepared_ligands"

RESULT_DIR = BASE_DIR / "results"

RESULT_DIR.mkdir(exist_ok=True)


def run_docking(compound, protein):

    receptor = PROTEIN_DIR / f"{protein}.pdbqt"

    ligand = LIGAND_DIR / f"{compound}.pdbqt"

    config_file = PROTEIN_DIR / f"{protein}_config.json"

    output_file = (
        RESULT_DIR / f"{compound}_{protein}_out.pdbqt"
    )

    log_file = (
        RESULT_DIR / f"{compound}_{protein}_log.txt"
    )

    # Verify required files

    for file in [VINA_PATH, receptor, ligand, config_file]:

        if not file.is_file():

            raise FileNotFoundError(
                f"Required file missing: {file}"
            )

    # Read binding site coordinates

    with open(config_file, "r") as file:

        config = json.load(file)

    command = [
        str(VINA_PATH),

        "--receptor", str(receptor),

        "--ligand", str(ligand),

        "--center_x", str(config["center_x"]),
        "--center_y", str(config["center_y"]),
        "--center_z", str(config["center_z"]),

        "--size_x", str(config["size_x"]),
        "--size_y", str(config["size_y"]),
        "--size_z", str(config["size_z"]),

        "--exhaustiveness", "8",

        "--num_modes", "9",

        "--cpu", "1",

        "--seed", "42",

        "--out", str(output_file)
    ]

    print(f"Running docking: {compound} + {protein}")

    output_file.unlink(missing_ok=True)

    # Execute AutoDock Vina

    process = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=600
    )

    log_file.write_text(
        process.stdout + "\n" + process.stderr,
        encoding="utf-8"
    )

    if process.returncode != 0:

        raise RuntimeError(process.stderr or process.stdout)

    # Extract docking scores

    scores = []

    with open(output_file, "r") as file:

        for line in file:

            if line.startswith("REMARK VINA RESULT:"):

                score = float(line.split()[3])

                scores.append(score)

    if not scores:

        raise ValueError("No docking scores generated")

    result = {
        "status": "success",
        "compound": compound,
        "protein": protein,
        "binding_energy": min(scores),
        "unit": "kcal/mol",
        "method": "AutoDock Vina",
        "source": "New computational docking simulation",
        "poses": len(scores),
        "all_scores": scores,
        "output_file": output_file.name,
        "interpretation": (
            "Exploratory molecular docking prediction. "
            "Clinical effectiveness is not established."
        )
    }

    return result


if __name__ == "__main__":

    result = run_docking("Quercetin", "MMP-13")

    print(json.dumps(result, indent=4))
