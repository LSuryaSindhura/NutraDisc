
import gemmi
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

PROTEIN_DIR = BASE_DIR / "proteins"

METALS = {
    "ZN", "CA", "MG", "FE",
    "MN", "CU", "NA", "K", "CO", "NI"
}


def inspect_protein(file_path):

    structure = gemmi.read_structure(str(file_path))

    chains = []
    ligands = []
    metals = []

    for chain in structure[0]:

        protein_residues = 0

        for residue in chain:

            name = residue.name

            if residue.is_water():
                continue

            if name in METALS:

                metals.append({
                    "name": name,
                    "chain": chain.name,
                    "residue": str(residue.seqid)
                })

            elif residue.het_flag == "A":

                protein_residues += 1

            else:

                ligands.append({
                    "name": name,
                    "chain": chain.name,
                    "residue": str(residue.seqid),
                    "atom_count": len(residue)
                })

        if protein_residues > 0:

            chains.append({
                "chain": chain.name,
                "residues": protein_residues
            })

    return {
        "protein": file_path.stem,
        "chains": chains,
        "ligands": ligands,
        "metals": metals
    }


if __name__ == "__main__":

    all_results = []

    files = sorted(
        list(PROTEIN_DIR.glob("*.pdb")) +
        list(PROTEIN_DIR.glob("*.cif"))
    )

    for file_path in files:

        try:

            result = inspect_protein(file_path)

            all_results.append(result)

            print("\nProtein:", result["protein"])

            print("Chains:", result["chains"])

            print("Ligands:", result["ligands"])

            print("Metals:", result["metals"])

        except Exception as error:

            print(f"Failed: {file_path.name} - {error}")

    output_file = (
        BASE_DIR / "data" / "protein_inspection.json"
    )

    output_file.write_text(
        json.dumps(all_results, indent=4),
        encoding="utf-8"
    )

    print("\nProtein inspection completed.")
