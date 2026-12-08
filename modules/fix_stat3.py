
from pathlib import Path
import subprocess
import sys

BASE_DIR = Path(__file__).resolve().parent.parent

PROTEIN_DIR = BASE_DIR / "prepared_proteins"

input_file = PROTEIN_DIR / "STAT3_repaired.pdb"

output_file = PROTEIN_DIR / "STAT3_noH.pdb"

removed = 0
lines = []

for line in input_file.read_text().splitlines():

    if line.startswith(("ATOM  ", "HETATM")):

        element = line[76:78].strip().upper()

        if element in ["H", "D"]:
            removed += 1
            continue

        lines.append(line)

    elif line.startswith("TER"):
        lines.append(line)

output_file.write_text(
    "\n".join(lines) + "\nEND\n"
)

print("Hydrogen atoms removed:", removed)

command = [
    sys.executable,
    "-m",
    "meeko.cli.mk_prepare_receptor",
    "--read_pdb",
    str(output_file),
    "-o",
    str(PROTEIN_DIR / "STAT3"),
    "-p",
    "--default_altloc=A"
]

subprocess.run(command, check=True)

print("STAT3 preparation successful.")
