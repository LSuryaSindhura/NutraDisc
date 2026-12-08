
import requests
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

url = "https://files.rcsb.org/download/9HG4.cif"

response = requests.get(url, timeout=60)
response.raise_for_status()

file_path = BASE_DIR / "proteins" / "NLRP3.cif"

file_path.write_bytes(response.content)

print("Downloaded: NLRP3 successfully")
