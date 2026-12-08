from modules.hub_analysis import identify_hubs
from modules.network_analysis import get_network
from flask import Flask, render_template, request, jsonify
from modules.binding_analysis import analyze_binding
from modules.docking import run_docking
from threading import Lock
from modules.enrichment_analysis import get_enrichment
import requests
from modules.molecular_viewer import get_structure

app = Flask(__name__)

docking_lock = Lock()

COMPOUNDS = {
    "Curcumin", "Quercetin", "Resveratrol",
    "Melatonin", "Baicalein"
}

PROTEINS = {
    "ADAMTS-5", "MMP-7", "MMP-13", "MMP-19",
    "TNF-alpha", "IL-6", "IL-1beta", "IKK-beta",
    "NLRP3", "MD-2", "HIF-1alpha", "SIRT1",
    "SOX9", "STAT3", "COL2A1", "ACAN"
}


@app.route("/")
def home():
    return render_template("index.html")



@app.route("/analyze", methods=["POST"])
def analyze():

    data = request.get_json(silent=True)

    if not isinstance(data, dict):
        return jsonify({
            "status": "error",
            "message": "Invalid request."
        }), 400

    compound = data.get("compound")
    protein = data.get("protein")
    mode = data.get("mode", "published")

    if (
        not isinstance(compound, str)
        or not isinstance(protein, str)
        or compound not in COMPOUNDS
        or protein not in PROTEINS
    ):
        return jsonify({
            "status": "error",
            "message": "Invalid compound or protein."
        }), 400

    LIVE_PROTEINS = {
        "MMP-13",
        "IL-1beta",
        "ADAMTS-5",
        "MMP-7",
        "MD-2"
    }

    try:

        if mode == "published":

            result = analyze_binding(compound, protein)

        elif mode == "live":

            if protein not in LIVE_PROTEINS:

                return jsonify({
                    "status": "error",
                    "message": (
                 "Live docking is currently available for "
                "MMP-13, IL-1beta, ADAMTS-5, MMP-7 and MD-2."
)
                }), 400

            if not docking_lock.acquire(blocking=False):

                return jsonify({
                    "status": "error",
                    "message": "Another docking job is running."
                }), 409

            try:

                result = run_docking(compound, protein)

            finally:

                docking_lock.release()

        else:

            return jsonify({
                "status": "error",
                "message": "Invalid analysis mode."
            }), 400

        return jsonify(result)

    except Exception as e:
        app.logger.exception("Analysis failed")
        return jsonify({
            "status": "error",
            "message": "Analysis failed. Check server logs."
        }), 500

@app.route("/network", methods=["GET"])
def network():

    try:

        result = get_network()

        result["hub_genes"] = identify_hubs(result)

        return jsonify(result)

    except Exception:

        app.logger.exception("Network analysis failed")

        return jsonify({
            "status": "error",
            "message": "Unable to retrieve protein network."
        }), 502

@app.route("/enrichment", methods=["POST"])
def enrichment():

    data = request.get_json(silent=True)

    if not isinstance(data, dict):
        return jsonify({
            "status": "error",
            "message": "Generate the PPI network first."
        }), 400

    nodes = data.get("nodes")

    if not isinstance(nodes, list) or not 1 <= len(nodes) <= 21:
        return jsonify({
            "status": "error",
            "message": "Invalid protein network."
        }), 400

    for node in nodes:

        if (
            not isinstance(node, dict)
            or not isinstance(node.get("data"), dict)
            or not isinstance(node["data"].get("id"), str)
            or not node["data"]["id"].isalnum()
            or len(node["data"]["id"]) > 30
        ):
            return jsonify({
                "status": "error",
                "message": "Invalid gene identifier."
            }), 400

    try:

        result = get_enrichment(data)

        return jsonify(result)

    except Exception:

        app.logger.exception("Enrichment analysis failed")

        return jsonify({
            "status": "error",
            "message": "Unable to retrieve enrichment results."
        }), 502

@app.route("/structure", methods=["GET"])
def structure():

    compound = request.args.get("compound", "")

    protein = request.args.get("protein", "")

    mode = request.args.get("mode", "protein")

    if mode not in ["protein", "ligand", "complex"]:

        return jsonify({
            "status": "error",
            "message": "Invalid visualization mode."
        }), 400

    if compound not in COMPOUNDS or protein not in PROTEINS:

        return jsonify({
            "status": "error",
            "message": "Invalid compound or protein."
        }), 400

    try:

        result = get_structure(
            compound,
            protein,
            mode
        )

        return jsonify(result)

    except FileNotFoundError:

        return jsonify({
            "status": "error",
            "message": "Molecular structure not found."
        }), 404

    except Exception:

        app.logger.exception("Visualization failed")

        return jsonify({
            "status": "error",
            "message": "Unable to load structure."
        }), 500


import os

if __name__ == "__main__":
    app.run(
        host="0.0.0.0",
        port=int(os.environ.get("PORT", 5000)),
        debug=False
    )