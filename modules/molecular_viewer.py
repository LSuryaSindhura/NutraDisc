
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

PROTEIN_DIR = BASE_DIR / "proteins"

LIGAND_DIR = BASE_DIR / "ligands"

PREPARED_DIR = BASE_DIR / "prepared_proteins"

RESULT_DIR = BASE_DIR / "results"


def get_structure(compound, protein, mode):

    if mode == "protein":

        if protein == "NLRP3":
            path = PROTEIN_DIR / "NLRP3.cif"
            file_format = "cif"

        else:
            path = PROTEIN_DIR / f"{protein}.pdb"
            file_format = "pdb"

        return {
            "status": "success",
            "mode": mode,
            "structure": path.read_text(),
            "format": file_format
        }

    elif mode == "ligand":

        path = LIGAND_DIR / f"{compound}.sdf"

        return {
            "status": "success",
            "mode": mode,
            "structure": path.read_text(),
            "format": "sdf"
        }

    elif mode == "complex":

        receptor = (
            PREPARED_DIR / f"{protein}.pdbqt"
        )

        ligand = (
            RESULT_DIR /
            f"{compound}_{protein}_out.pdbqt"
        )

        if not receptor.exists() or not ligand.exists():

            return {
                "status": "error",
                "message": (
                    "Run live molecular docking "
                    "for this combination first."
                )
            }

        ligand_text = ligand.read_text()

        # Extract the first ranked docking pose

        if "ENDMDL" in ligand_text:
            ligand_text = ligand_text.split("ENDMDL")[0]
            ligand_text += "\nENDMDL\n"

        return {
            "status": "success",
            "mode": mode,
            "protein_structure": receptor.read_text(),
            "ligand_structure": ligand_text,
            "format": "pdbqt"
        }

    else:

        return {
            "status": "error",
            "message": "Invalid visualization mode."
        }
