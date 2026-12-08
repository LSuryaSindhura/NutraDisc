
import requests
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

PROTEIN_DIR = BASE_DIR / "proteins"
PROTEIN_DIR.mkdir(exist_ok=True)

proteins = {
    "ADAMTS-5": "6YJM",
    "MMP-7": "7WXX",
    "MMP-13": "2OW9",
    "TNF-alpha": "2AZ5",
    "IL-6": "1P9M",
    "IL-1beta": "8C3U",
    "IKK-beta": "4KIK",
    "NLRP3": "9HG4",
    "MD-2": "2E59",
    "HIF-1alpha": "4ZPR",
    "SIRT1": "4I5I",
    "SOX9": "4EUW",
    "STAT3": "6NJS",
    "COL2A1": "6JEC",
    "ACAN": "9DFF"
}


def download_protein(name, url):

    try:

        response = requests.get(url, timeout=60)
        response.raise_for_status()

        if not any(
            line.startswith("ATOM  ")
            for line in response.text.splitlines()
        ):
            raise ValueError("Invalid PDB structure")

        file_path = PROTEIN_DIR / f"{name}.pdb"

        file_path.write_bytes(response.content)

        print(f"Downloaded: {name}")

    except Exception as error:

        print(f"Failed: {name} - {error}")


if __name__ == "__main__":

    for name, pdb_id in proteins.items():

        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

        download_protein(name, url)

    # Download MMP-19 from AlphaFold

    try:

        api_url = (
            "https://alphafold.ebi.ac.uk/api/prediction/Q99542"
        )

        response = requests.get(api_url, timeout=60)
        response.raise_for_status()

        models = response.json()

        pdb_url = models[0]["pdbUrl"]

        download_protein("MMP-19", pdb_url)

    except Exception as error:

        print(f"Failed: MMP-19 - {error}")

    print("Protein download process completed.")
