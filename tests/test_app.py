import pytest

from app import EXAMPLES, app
from test_molecule3d import ETHANOL_2D


@pytest.fixture
def client():
    app.config["TESTING"] = True
    return app.test_client()


def test_home_page(client):
    res = client.get("/")
    assert res.status_code == 200
    html = res.get_data(as_text=True)
    assert "Molecule 3D Projector" in html
    assert "3Dmol" in html
    for name in EXAMPLES:
        assert name in html


def test_static_files(client):
    for name in ("app.js", "sketcher.js", "style.css"):
        assert client.get(f"/static/{name}").status_code == 200


def test_3d_from_drawing(client):
    res = client.post("/api/3d", json={"molblock": ETHANOL_2D})
    assert res.status_code == 200
    data = res.get_json()
    assert data["formula"] == "C2H6O"
    assert data["num_atoms"] == 9
    assert data["forcefield"] == "MMFF94"
    assert set(data["files"]) == {"mol", "sdf", "xyz", "pdb"}
    assert "V2000" in data["files"]["mol"]


def test_3d_from_smiles(client):
    data = client.post("/api/3d", json={"smiles": "c1ccccc1"}).get_json()
    assert data["formula"] == "C6H6"
    assert data["molecular_weight"] == pytest.approx(78.11, abs=0.01)


def test_3d_error_message(client):
    res = client.post("/api/3d", json={"smiles": "C(C)(C)(C)(C)C"})
    assert res.status_code == 400
    assert "at most 4" in res.get_json()["error"]


def test_3d_needs_input(client):
    res = client.post("/api/3d", json={})
    assert res.status_code == 400
    assert "molblock" in res.get_json()["error"]


def test_3d_bad_seed(client):
    res = client.post("/api/3d", json={"smiles": "C", "seed": "x"})
    assert res.status_code == 400


def test_random_conformer(client):
    res = client.post("/api/3d", json={"smiles": "CCCCO", "seed": 123, "conformers": 1})
    assert res.status_code == 200


def test_not_json(client):
    res = client.post("/api/3d", data="hello")
    assert res.status_code == 400


def test_drawing_from_smiles(client):
    data = client.post("/api/drawing", json={"smiles": "CCO"}).get_json()
    assert [a["element"] for a in data["atoms"]] == ["C", "C", "O"]
    assert len(data["bonds"]) == 2


def test_drawing_bad_smiles(client):
    res = client.post("/api/drawing", json={"smiles": "xyz"})
    assert res.status_code == 400


@pytest.mark.parametrize("smiles", list(EXAMPLES.values()))
def test_all_examples_work(client, smiles):
    assert client.post("/api/drawing", json={"smiles": smiles}).status_code == 200
    assert client.post("/api/3d", json={"smiles": smiles}).status_code == 200
