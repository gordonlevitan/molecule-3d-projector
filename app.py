"""Flask web app: draw a molecule in 2D and see it in 3D."""

from flask import Flask, jsonify, render_template, request

import molecule3d
from molecule3d import MoleculeError

app = Flask(__name__)

EXAMPLES = {
    "Ethanol": "CCO",
    "Cyclohexane": "C1CCCCC1",
    "Benzene": "c1ccccc1",
    "Aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "Caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "Glucose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "Ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "Adamantane": "C1C2CC3CC1CC(C2)C3",
    "Serotonin": "NCCc1c[nH]c2ccc(O)cc12",
    "Cholesterol": "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
}


def _error(message, status=400):
    return jsonify({"error": message}), status


@app.get("/")
def index():
    return render_template("index.html", examples=EXAMPLES)


@app.post("/api/3d")
def api_3d():
    """Body: {"molblock": "..."} or {"smiles": "..."}; optional "seed" and "conformers"."""
    data = request.get_json(silent=True) or {}
    seed = data.get("seed", 42)
    conformers = data.get("conformers", molecule3d.DEFAULT_CONFORMERS)
    if not isinstance(seed, int) or not isinstance(conformers, int):
        return _error("'seed' and 'conformers' must be integers.")
    try:
        if data.get("molblock"):
            result = molecule3d.molblock_to_3d(data["molblock"], seed, conformers)
        elif data.get("smiles"):
            result = molecule3d.smiles_to_3d(data["smiles"], seed, conformers)
        else:
            return _error("Send a 'molblock' (a drawing) or a 'smiles' string.")
    except MoleculeError as err:
        return _error(str(err))
    body = result.summary()
    body["files"] = {fmt: result.export(fmt) for fmt in molecule3d.EXPORT_FORMATS}
    return jsonify(body)


@app.post("/api/drawing")
def api_drawing():
    """SMILES -> 2D atoms and bonds, so the sketcher can show and edit it."""
    data = request.get_json(silent=True) or {}
    try:
        mol = molecule3d.from_smiles(data.get("smiles", ""))
    except MoleculeError as err:
        return _error(str(err))
    return jsonify(molecule3d.to_drawing(mol))


if __name__ == "__main__":
    app.run(debug=True)
