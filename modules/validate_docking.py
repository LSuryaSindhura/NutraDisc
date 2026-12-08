
import requests
import subprocess
import sys
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from meeko import MoleculePreparation
from meeko import PDBQTWriterLegacy

from modules.docking import run_docking

BASE_DIR = Path(__file__).resolve().parent.parent

VALIDATION_DIR = BASE_DIR / "results" / "validation"

VALIDATION_DIR.mkdir(parents=True, exist_ok=True)

# Download experimental SP6 ligand

url = "https://models.rcsb.org/v1/2ow9/ligand"

response = requests.get(
    url,
    params={
        "auth_asym_id": "A",
        "auth_seq_id": 501,
        "encoding": "sdf"
    },
    timeout=60
)

response.raise_for_status()

reference_file = VALIDATION_DIR / "SP6_reference.sdf"

reference_file.write_bytes(response.content)

reference = Chem.SDMolSupplier(
    str(reference_file)
)[0]

if reference is None:
    raise ValueError("Invalid reference ligand")

print("Experimental SP6 ligand downloaded")

# Prepare ligand for docking

mol = Chem.AddHs(reference, addCoords=True)

preparator = MoleculePreparation()

setups = preparator.prepare(mol)

pdbqt, success, error = (
    PDBQTWriterLegacy.write_string(setups[0])
)

if not success:
    raise ValueError(error)

ligand_file = (
    BASE_DIR / "prepared_ligands" / "SP6.pdbqt"
)

ligand_file.write_text(pdbqt)

print("SP6 ligand prepared successfully")

# Perform redocking

result = run_docking("SP6", "MMP-13")

print("Redocking completed")

# Convert predicted poses into SDF format

docked_file = (
    BASE_DIR / "results" / result["output_file"]
)

predicted_file = (
    VALIDATION_DIR / "SP6_predicted.sdf"
)

subprocess.run([
    sys.executable,
    "-m",
    "meeko.cli.mk_export",
    str(docked_file),
    "-s",
    str(predicted_file)
], check=True)

# Read the highest-ranked predicted pose

predicted = Chem.SDMolSupplier(
    str(predicted_file)
)[0]

if predicted is None:
    raise ValueError("Predicted pose could not be read")

reference = Chem.RemoveHs(reference)
predicted = Chem.RemoveHs(predicted)

if reference.GetNumAtoms() != predicted.GetNumAtoms():
    raise ValueError("Ligand atom counts do not match")

# Calculate RMSD without superimposing ligands

rmsd = rdMolAlign.CalcRMS(
    predicted,
    reference
)

# Validation result

validation = {
    "protein": "MMP-13",
    "reference_ligand": "SP6",
    "pdb_id": "2OW9",
    "binding_energy": result["binding_energy"],
    "rmsd_angstrom": round(rmsd, 3),
    "threshold_angstrom": 2.0,
    "validation": (
        "PASS" if rmsd <= 2.0 else "FAIL"
    )
}

print("\n--- VALIDATION RESULT ---")

print(json.dumps(validation, indent=4))

output_file = (
    VALIDATION_DIR / "validation_result.json"
)

output_file.write_text(
    json.dumps(validation, indent=4)
)
