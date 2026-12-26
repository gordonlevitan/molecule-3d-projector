import math

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolTransforms as T

import molecule3d
from molecule3d import MoleculeError

# A 2D drawing of ethanol as the sketcher sends it (heavy atoms only, z = 0).
ETHANOL_2D = """
  MolecularProjector 2D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
"""


def drawing(atoms, bonds, charges=()):
    """Build a 2D MOL block like the sketcher does."""
    lines = ["", "  test", "", f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000"]
    for i, el in enumerate(atoms):
        lines.append(f"{i * 1.5:10.4f}{0:10.4f}{0:10.4f} {el:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for a, b, order in bonds:
        lines.append(f"{a:3d}{b:3d}{order:3d}  0")
    if charges:
        lines.append(f"M  CHG{len(charges):3d}" + "".join(f"{i:4d}{c:4d}" for i, c in charges))
    lines.append("M  END")
    return "\n".join(lines) + "\n"


def coords(mol):
    return mol.GetConformer().GetPositions()


def heavy_bond_lengths(mol, a, b, order):
    conf = mol.GetConformer()
    return [
        T.GetBondLength(conf, bd.GetBeginAtomIdx(), bd.GetEndAtomIdx())
        for bd in mol.GetBonds()
        if {bd.GetBeginAtom().GetSymbol(), bd.GetEndAtom().GetSymbol()} == {a, b}
        and bd.GetBondTypeAsDouble() == order
    ]


# ------------------------------------------------------------------ reading

def test_drawing_of_ethanol_gets_hydrogens_and_3d():
    result = molecule3d.molblock_to_3d(ETHANOL_2D)
    assert result.formula == "C2H6O"
    assert result.mol.GetNumAtoms() == 9
    assert result.smiles == "CCO"
    z = coords(result.mol)[:, 2]
    assert np.ptp(z) > 0.5, "the structure must not stay flat"


def test_smiles_and_drawing_give_the_same_molecule():
    assert molecule3d.smiles_to_3d("OCC").smiles == molecule3d.molblock_to_3d(ETHANOL_2D).smiles


def test_molecular_weight_of_aspirin():
    result = molecule3d.smiles_to_3d("CC(=O)Oc1ccccc1C(=O)O")
    assert result.formula == "C9H8O4"
    assert result.molecular_weight == pytest.approx(180.16, abs=0.01)


def test_kekule_benzene_from_drawing_is_aromatic():
    mb = drawing(["C"] * 6, [(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)])
    result = molecule3d.molblock_to_3d(mb)
    assert result.smiles == "c1ccccc1"


@pytest.mark.parametrize("text", ["", "   "])
def test_empty_input(text):
    with pytest.raises(MoleculeError, match="empty"):
        molecule3d.from_molblock(text)
    with pytest.raises(MoleculeError):
        molecule3d.from_smiles(text)


def test_invalid_smiles():
    with pytest.raises(MoleculeError, match="not a valid SMILES"):
        molecule3d.from_smiles("C1CC(")


def test_five_bonds_on_carbon_names_the_atom():
    mb = drawing(["C"] * 6, [(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1), (1, 6, 1)])
    with pytest.raises(MoleculeError, match=r"Atom 1 \(C\) has 5 bonds.*at most 4"):
        molecule3d.from_molblock(mb)


def test_four_bonds_on_neutral_nitrogen_suggests_a_charge():
    mb = drawing(["N", "C", "C", "C", "C"], [(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1)])
    with pytest.raises(MoleculeError, match=r"Atom 1 \(N\).*\+ charge"):
        molecule3d.from_molblock(mb)


def test_charged_nitrogen_is_accepted():
    mb = drawing(["N", "C", "C", "C", "C"], [(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1)], charges=[(1, 1)])
    result = molecule3d.molblock_to_3d(mb)
    assert result.formula == "C4H12N+"
    assert result.summary()["charge"] == 1


def test_too_big_molecule_is_refused():
    with pytest.raises(MoleculeError, match="limit"):
        molecule3d.from_smiles("C" * (molecule3d.MAX_HEAVY_ATOMS + 1))


def test_pyrrole_nh_is_fine():
    assert molecule3d.smiles_to_3d("c1cc[nH]c1").formula == "C4H5N"


# ------------------------------------------------------------------ geometry

def test_bond_lengths_are_chemical():
    mol = molecule3d.smiles_to_3d("CC=CC#CC(=O)O").mol
    assert heavy_bond_lengths(mol, "C", "C", 2)[0] == pytest.approx(1.34, abs=0.03)
    assert heavy_bond_lengths(mol, "C", "C", 3)[0] == pytest.approx(1.20, abs=0.03)
    assert heavy_bond_lengths(mol, "C", "O", 2)[0] == pytest.approx(1.21, abs=0.03)
    for d in heavy_bond_lengths(mol, "C", "H", 1):
        assert d == pytest.approx(1.09, abs=0.03)


def test_ethane_cc_bond():
    mol = molecule3d.smiles_to_3d("CC").mol
    assert heavy_bond_lengths(mol, "C", "C", 1)[0] == pytest.approx(1.53, abs=0.03)


def test_methane_is_tetrahedral():
    mol = molecule3d.smiles_to_3d("C").mol
    conf = mol.GetConformer()
    for i in range(1, 5):
        for j in range(i + 1, 5):
            assert T.GetAngleDeg(conf, i, 0, j) == pytest.approx(109.47, abs=1.0)


def test_triple_bond_is_linear():
    mol = molecule3d.smiles_to_3d("CC#CC").mol
    conf = mol.GetConformer()
    assert T.GetAngleDeg(conf, 0, 1, 2) == pytest.approx(180, abs=2)


def test_benzene_is_flat():
    mol = molecule3d.smiles_to_3d("c1ccccc1").mol
    pos = coords(mol)  # all 12 atoms, hydrogens too
    centered = pos - pos.mean(axis=0)
    smallest_singular_value = np.linalg.svd(centered)[1][-1]
    assert smallest_singular_value < 0.05


def test_cyclohexane_is_a_chair():
    mol = molecule3d.smiles_to_3d("C1CCCCC1").mol
    conf = mol.GetConformer()
    ring = [0, 1, 2, 3, 4, 5]
    torsions = [T.GetDihedralDeg(conf, *(ring[(i + k) % 6] for k in range(4))) for i in range(6)]
    for t in torsions:
        assert abs(t) == pytest.approx(55, abs=6)
    # In a chair the signs alternate.
    signs = [math.copysign(1, t) for t in torsions]
    assert all(signs[i] != signs[i + 1] for i in range(5))


def test_stereo_from_smiles_is_kept():
    l_alanine = molecule3d.smiles_to_3d("C[C@H](N)C(=O)O")
    d_alanine = molecule3d.smiles_to_3d("C[C@@H](N)C(=O)O")
    assert l_alanine.smiles != d_alanine.smiles
    assert Chem.CanonSmiles(l_alanine.smiles) == Chem.CanonSmiles("C[C@H](N)C(=O)O")


def test_same_seed_gives_same_structure():
    a = coords(molecule3d.smiles_to_3d("CCCCO", seed=7).mol)
    b = coords(molecule3d.smiles_to_3d("CCCCO", seed=7).mol)
    assert np.allclose(a, b)


def test_lowest_energy_conformer_is_kept():
    best = molecule3d.smiles_to_3d("CCCCCCO")
    singles = [molecule3d.smiles_to_3d("CCCCCCO", seed=s, conformers=1).energy for s in range(1, 6)]
    assert best.energy <= min(singles) + 0.5


def test_one_conformer_is_returned():
    assert molecule3d.smiles_to_3d("CCCC").mol.GetNumConformers() == 1


def test_mmff_is_used_for_organic_molecules():
    result = molecule3d.smiles_to_3d("CCO")
    assert result.forcefield == "MMFF94"
    assert result.energy is not None


def test_cage_molecule_adamantane():
    result = molecule3d.smiles_to_3d("C1C2CC3CC1CC(C2)C3")
    assert result.formula == "C10H16"


# ------------------------------------------------------------------ stereochemistry

def drawing_to_molblock(d):
    """The MOL block the sketcher sends for a drawing it got from to_drawing()."""
    codes = {None: 0, "wedge": 1, "hash": 6}
    lines = ["", "  test", "", f"{len(d['atoms']):3d}{len(d['bonds']):3d}  0  0  0  0  0  0  0  0999 V2000"]
    for a in d["atoms"]:
        lines.append(f"{a['x']:10.4f}{a['y']:10.4f}{0:10.4f} {a['element']:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for b in d["bonds"]:
        lines.append(f"{b['a'] + 1:3d}{b['b'] + 1:3d}{b['order']:3d}{codes[b['stereo']]:3d}")
    return "\n".join(lines + ["M  END"]) + "\n"


def alanine(stereo):
    """CH3 left, COOH right, NH2 up; the wedge/hash bond goes from C2 to N."""
    return drawing_to_molblock({
        "atoms": [{"element": el, "x": x, "y": y} for el, x, y in
                  [("C", -1.3, -0.75), ("C", 0, 0), ("N", 0, 1.5), ("C", 1.3, -0.75), ("O", 2.6, 0), ("O", 1.3, -2.25)]],
        "bonds": [{"a": a, "b": b, "order": o, "stereo": s} for a, b, o, s in
                  [(0, 1, 1, None), (1, 2, 1, stereo), (1, 3, 1, None), (3, 4, 2, None), (3, 5, 1, None)]],
    })


@pytest.mark.parametrize("stereo, label", [("wedge", "R"), ("hash", "S")])
def test_wedge_and_hash_give_opposite_enantiomers(stereo, label):
    # Checked by hand: N > COOH > CH3 runs clockwise on paper. With N toward the
    # viewer the H points away, so clockwise is R.
    for seed in range(1, 5):
        result = molecule3d.molblock_to_3d(alanine(stereo), seed=seed, conformers=1)
        assert result.stereocenters == [{"atom": 2, "element": "C", "label": label, "defined": True}]


def test_undefined_stereocenter_is_reported():
    result = molecule3d.molblock_to_3d(alanine(None))
    assert [(c["atom"], c["defined"]) for c in result.stereocenters] == [(2, False)]


def test_no_stereocenters():
    assert molecule3d.smiles_to_3d("CCO").summary()["stereocenters"] == []


@pytest.mark.parametrize("smiles, torsion", [("C/C=C/C", 180), ("C/C=C\\C", 0)])
def test_cis_and_trans_butene(smiles, torsion):
    mol = molecule3d.smiles_to_3d(smiles).mol
    assert abs(T.GetDihedralDeg(mol.GetConformer(), 0, 1, 2, 3)) == pytest.approx(torsion, abs=5)


@pytest.mark.parametrize("smiles", [
    "C[C@H](N)C(=O)O",
    "C[C@@H](N)C(=O)O",
    "C/C=C/C",
    "C/C=C\\C",
    "C[C@H]1CC[C@@H](C)CC1",
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
])
def test_stereo_survives_the_sketcher(smiles):
    d = molecule3d.to_drawing(molecule3d.from_smiles(smiles))
    assert molecule3d.molblock_to_3d(drawing_to_molblock(d)).smiles == Chem.CanonSmiles(smiles)


# ------------------------------------------------------------------ 2D for the sketcher

def test_to_drawing_is_kekulized_without_hydrogens():
    d = molecule3d.to_drawing(molecule3d.from_smiles("c1ccccc1O"))
    assert len(d["atoms"]) == 7
    orders = sorted(b["order"] for b in d["bonds"])
    assert orders == [1, 1, 1, 1, 2, 2, 2]


def test_to_drawing_bond_length_about_1_5():
    d = molecule3d.to_drawing(molecule3d.from_smiles("CC"))
    a, b = d["atoms"]
    assert math.hypot(a["x"] - b["x"], a["y"] - b["y"]) == pytest.approx(1.5, abs=0.1)


# ------------------------------------------------------------------ export

@pytest.mark.parametrize("fmt", molecule3d.EXPORT_FORMATS)
def test_export_formats_can_be_read_back(fmt):
    result = molecule3d.smiles_to_3d("CCO")
    text = result.export(fmt)
    if fmt == "xyz":
        lines = text.splitlines()
        assert int(lines[0]) == 9
        assert len(lines) == 11
        return
    reader = {"mol": Chem.MolFromMolBlock, "sdf": Chem.MolFromMolBlock, "pdb": Chem.MolFromPDBBlock}[fmt]
    mol = reader(text, removeHs=False)
    assert mol.GetNumAtoms() == 9
    assert np.ptp(coords(mol)[:, 2]) > 0.5


def test_unknown_export_format():
    with pytest.raises(MoleculeError, match="Unknown format"):
        molecule3d.smiles_to_3d("C").export("docx")


# ------------------------------------------------------------------ command line

def test_cli_writes_file(tmp_path, capsys):
    out = tmp_path / "ethanol.xyz"
    assert molecule3d.main(["CCO", "-o", str(out)]) == 0
    assert out.read_text().splitlines()[0].strip() == "9"
    assert "C2H6O" in capsys.readouterr().err


def test_cli_reads_mol_file(tmp_path, capsys):
    src = tmp_path / "ethanol.mol"
    src.write_text(ETHANOL_2D)
    assert molecule3d.main([str(src)]) == 0
    assert "V2000" in capsys.readouterr().out


def test_cli_error(capsys):
    assert molecule3d.main(["C(C)(C)(C)(C)C"]) == 1
    assert "at most 4" in capsys.readouterr().err
