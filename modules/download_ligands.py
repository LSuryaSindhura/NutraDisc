
import requests
import time
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

LIGAND_DIR = BASE_DIR / "ligands"
LIGAND_DIR.mkdir(exist_ok=True)

compounds = [
    "Curcumin",
    "Quercetin",
    "Resveratrol",
    "Melatonin",
    "Baicalein"
]


def download_ligand(compound):

    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"
        f"compound/name/{compound}/SDF?record_type=3d"
    )

    try:

        response = requests.get(url, timeout=60)
        response.raise_for_status()

        if "$$$$" not in response.text:
            raise ValueError("Invalid SDF structure")

        file_path = LIGAND_DIR / f"{compound}.sdf"

        file_path.write_bytes(response.content)

        print(f"Downloaded: {compound}")

    except Exception as error:

        print(f"Failed: {compound} - {error}")


if __name__ == "__main__":

    for compound in compounds:

        download_ligand(compound)

        time.sleep(1)

    print("Ligand download process completed.")
