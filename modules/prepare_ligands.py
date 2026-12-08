
from pathlib import Path
from rdkit import Chem
from meeko import MoleculePreparation
from meeko import PDBQTWriterLegacy

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_DIR = BASE_DIR / "ligands"

OUTPUT_DIR = BASE_DIR / "prepared_ligands"

OUTPUT_DIR.mkdir(exist_ok=True)

compounds = [
    "Curcumin",
    "Quercetin",
    "Resveratrol",
    "Melatonin",
    "Baicalein"
]


def prepare_ligand(compound):

    try:

        input_file = INPUT_DIR / f"{compound}.sdf"

        output_file = OUTPUT_DIR / f"{compound}.pdbqt"

        supplier = Chem.SDMolSupplier(
            str(input_file),
            removeHs=False
        )

        mol = supplier[0]

        if mol is None:
            raise ValueError("Invalid molecular structure")

        mol = Chem.AddHs(mol, addCoords=True)

        if not mol.GetConformer().Is3D():
            raise ValueError("3D coordinates not available")

        preparator = MoleculePreparation()

        setups = preparator.prepare(mol)

        pdbqt_string, success, error = (
            PDBQTWriterLegacy.write_string(setups[0])
        )

        if not success:
            raise ValueError(error)

        output_file.write_text(pdbqt_string)

        print(f"Prepared: {compound}")

    except Exception as error:

        print(f"Failed: {compound} - {error}")


if __name__ == "__main__":

    for compound in compounds:

        prepare_ligand(compound)

    print("Ligand preparation process completed.")
