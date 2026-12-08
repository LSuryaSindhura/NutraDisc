
import pandas as pd
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_PATH = BASE_DIR / "data" / "docking_scores.csv"

df = pd.read_csv(DATA_PATH)


def analyze_binding(compound, protein):

    match = df[
        (df["compound"] == compound) &
        (df["protein"] == protein)
    ]

    if match.empty:
        return {
            "status": "not_found",
            "message": "Published score not available for this combination."
        }

    energy = float(match.iloc[0]["binding_energy"])

    return {
        "status": "success",
        "compound": compound,
        "protein": protein,
        "binding_energy": energy,
        "unit": "kcal/mol",
        "method": "AutoDock 4.2.6",
        "source": "Base paper - published docking results",
        "interpretation": (
            "Predicted molecular binding. "
            "Clinical effectiveness is not established."
        )
    }
