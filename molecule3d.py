"""Turn a 2D molecule drawing (MOL block) or a SMILES string into a 3D structure.

The steps are:
1. read the structure with RDKit and check valences,
2. add the hydrogens,
3. build 3D coordinates with ETKDG (distance geometry),
4. relax them with the MMFF94 force field (UFF if MMFF has no parameters).

Run ``python molecule3d.py --help`` for the command line.
"""

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdDepictor, rdMolDescriptors, rdMolTransforms

RDLogger.DisableLog("rdApp.*")

MAX_HEAVY_ATOMS = 200
EXPORT_FORMATS = ("mol", "sdf", "xyz", "pdb")
DEFAULT_CONFORMERS = 10   # shapes tried; the lowest-energy one is kept
MAX_CONFORMERS = 50


class MoleculeError(ValueError):
    """A problem with the user's molecule, with a message meant for the user."""


@dataclass
class Result3D:
    mol: Chem.Mol           # with hydrogens and one 3D conformer
    forcefield: str         # "MMFF94", "UFF" or "none"
    energy: float | None    # kcal/mol, after optimization
    undefined_stereo: list[int] = field(default_factory=list)  # stereocenters the input left open (1-based)

    @property
    def formula(self) -> str:
        return rdMolDescriptors.CalcMolFormula(self.mol)

    @property
    def molecular_weight(self) -> float:
        return Descriptors.MolWt(self.mol)

    @property
    def smiles(self) -> str:
        return Chem.MolToSmiles(Chem.RemoveHs(self.mol))

    @property
    def stereocenters(self) -> list[dict]:
        """R/S label of each stereocenter in the 3D model; `defined` is False if the input left it open."""
        return [
            {"atom": idx + 1, "element": self.mol.GetAtomWithIdx(idx).GetSymbol(),
             "label": label, "defined": idx + 1 not in self.undefined_stereo}
            for idx, label in _chiral_centers(self.mol) if label.upper() in ("R", "S")
        ]

    def export(self, fmt: str) -> str:
        return export(self.mol, fmt)

    def summary(self) -> dict:
        return {
            "formula": self.formula,
            "molecular_weight": round(self.molecular_weight, 3),
            "smiles": self.smiles,
            "num_atoms": self.mol.GetNumAtoms(),
            "num_heavy_atoms": self.mol.GetNumHeavyAtoms(),
            "charge": Chem.GetFormalCharge(self.mol),
            "stereocenters": self.stereocenters,
            "forcefield": self.forcefield,
            "energy": None if self.energy is None else round(self.energy, 3),
        }


# ---------------------------------------------------------------- reading

def _describe_valence_problem(mol: Chem.Mol) -> str | None:
    """Return a readable message for the first atom with too many bonds."""
    mol.UpdatePropertyCache(strict=False)
    table = Chem.GetPeriodicTable()
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        allowed = [v for v in table.GetValenceList(atom.GetAtomicNum()) if v >= 0]
        if not allowed:
            continue
        # A positive charge on N/O/... allows one more bond (ammonium), a
        # negative one on C allows one less... RDKit handles this with the
        # isoelectronic element, so compare with that element's valences.
        charge = atom.GetFormalCharge()
        iso = atom.GetAtomicNum() - charge
        if 0 < iso <= 118 and charge != 0:
            allowed = [v for v in table.GetValenceList(iso) if v >= 0] or allowed
        bonds = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()) + atom.GetNumExplicitHs()
        if bonds > max(allowed):
            charge_text = ""
            if charge:
                charge_text = f" with charge {charge:+d}"
            return (
                f"Atom {atom.GetIdx() + 1} ({symbol}{charge_text}) has {bonds:g} bonds, "
                f"but {symbol} can have at most {max(allowed)}."
                + (" Did you mean to give it a + charge?" if symbol in ("N", "P", "O", "S") and charge == 0 else "")
            )
    return None


def _check_and_finish(mol: Chem.Mol | None, source: str) -> Chem.Mol:
    if mol is None:
        raise MoleculeError(f"Could not read the {source}.")
    if mol.GetNumAtoms() == 0:
        raise MoleculeError("The drawing is empty. Draw a molecule first.")
    if mol.GetNumHeavyAtoms() > MAX_HEAVY_ATOMS:
        raise MoleculeError(
            f"The molecule has {mol.GetNumHeavyAtoms()} heavy atoms; the limit is {MAX_HEAVY_ATOMS}."
        )
    try:
        Chem.SanitizeMol(mol)
    except Chem.AtomValenceException as err:
        raise MoleculeError(_describe_valence_problem(mol) or str(err)) from None
    except Chem.KekulizeException:
        raise MoleculeError(
            "The aromatic ring cannot be written with alternating single and double bonds. "
            "Check the bonds of the ring."
        ) from None
    except Exception as err:  # RDKit raises several exception types
        raise MoleculeError(f"The structure is not valid: {err}") from None
    # Reading with sanitize=False skips this; without it cis/trans from a SMILES is lost.
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def from_smiles(smiles: str) -> Chem.Mol:
    smiles = (smiles or "").strip()
    if not smiles:
        raise MoleculeError("Type a SMILES string first.")
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        raise MoleculeError(f"'{smiles}' is not a valid SMILES string.")
    return _check_and_finish(mol, "SMILES")


def from_molblock(molblock: str) -> Chem.Mol:
    if not molblock or not molblock.strip():
        raise MoleculeError("The drawing is empty. Draw a molecule first.")
    mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
    return _check_and_finish(mol, "drawing")


def from_file(path: str | Path) -> Chem.Mol:
    path = Path(path)
    text = path.read_text()
    if path.suffix.lower() in (".mol", ".sdf"):
        return from_molblock(text.split("$$$$")[0])
    return from_smiles(text.split()[0] if text.split() else "")


# ---------------------------------------------------------------- 3D

def _chiral_centers(mol: Chem.Mol) -> list[tuple[int, str]]:
    """(atom index, "R" / "S" / "?") for each tetrahedral stereocenter."""
    return Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)


def _forcefield(mol: Chem.Mol, conf_id: int):
    """MMFF94 force field for one conformer, or UFF when MMFF has no parameters."""
    if AllChem.MMFFHasAllMoleculeParams(mol):
        props = AllChem.MMFFGetMoleculeProperties(mol)
        return "MMFF94", AllChem.MMFFGetMoleculeForceField(mol, props, confId=conf_id)
    if AllChem.UFFHasAllMoleculeParams(mol):
        return "UFF", AllChem.UFFGetMoleculeForceField(mol, confId=conf_id)
    return "none", None


def make_3d(mol: Chem.Mol, seed: int = 42, conformers: int = DEFAULT_CONFORMERS) -> Result3D:
    """Add hydrogens, build `conformers` 3D shapes, optimize them and keep the lowest-energy one."""
    undefined = [idx + 1 for idx, label in _chiral_centers(mol) if label == "?"]
    mol = Chem.AddHs(Chem.Mol(mol))
    mol.RemoveAllConformers()
    conformers = max(1, min(int(conformers), MAX_CONFORMERS))

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    conf_ids = list(AllChem.EmbedMultipleConfs(mol, conformers, params))
    if not conf_ids:
        # Difficult cases (cages, strained rings): start from random coordinates.
        params.useRandomCoords = True
        conf_ids = list(AllChem.EmbedMultipleConfs(mol, conformers, params))
        if not conf_ids:
            raise MoleculeError("Could not build 3D coordinates for this molecule.")

    best_id, forcefield, energy = conf_ids[0], "none", None
    for conf_id in conf_ids:
        forcefield, ff = _forcefield(mol, conf_id)
        if ff is None:
            break
        ff.Minimize(maxIts=2000)
        e = ff.CalcEnergy()
        if energy is None or e < energy:
            best_id, energy = conf_id, e

    best = Chem.Mol(mol, confId=best_id)
    # The 3D coordinates define the stereochemistry the drawing left open.
    Chem.AssignStereochemistryFrom3D(best)
    return Result3D(mol=best, forcefield=forcefield, energy=energy, undefined_stereo=undefined)


def smiles_to_3d(smiles: str, seed: int = 42, conformers: int = DEFAULT_CONFORMERS) -> Result3D:
    return make_3d(from_smiles(smiles), seed, conformers)


def molblock_to_3d(molblock: str, seed: int = 42, conformers: int = DEFAULT_CONFORMERS) -> Result3D:
    return make_3d(from_molblock(molblock), seed, conformers)


# ---------------------------------------------------------------- 2D for the sketcher

def to_drawing(mol: Chem.Mol) -> dict:
    """2D coordinates (in Ångström) of the heavy atoms, for loading into the sketcher."""
    mol = Chem.RemoveHs(Chem.Mol(mol))
    Chem.Kekulize(mol, clearAromaticFlags=True)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    # Scale to the usual 1.5 Å drawing bond length (CoordGen uses 1.0).
    lengths = [rdMolTransforms.GetBondLength(conf, b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    scale = 1.5 / (sum(lengths) / len(lengths)) if lengths else 1.0
    atoms = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        atoms.append({
            "element": atom.GetSymbol(),
            "x": round(pos.x * scale, 4),
            "y": round(pos.y * scale, 4),
            "charge": atom.GetFormalCharge(),
        })
    # Wedge and hash bonds; the narrow end is the first atom ("a") of the bond.
    Chem.WedgeMolBonds(mol, conf)
    stereo = {Chem.BondDir.BEGINWEDGE: "wedge", Chem.BondDir.BEGINDASH: "hash"}
    bonds = [
        {"a": b.GetBeginAtomIdx(), "b": b.GetEndAtomIdx(), "order": int(b.GetBondTypeAsDouble()),
         "stereo": stereo.get(b.GetBondDir())}
        for b in mol.GetBonds()
    ]
    return {"atoms": atoms, "bonds": bonds}


# ---------------------------------------------------------------- export

def export(mol: Chem.Mol, fmt: str) -> str:
    fmt = fmt.lower().lstrip(".")
    if fmt == "mol":
        return Chem.MolToMolBlock(mol)
    if fmt == "sdf":
        return Chem.MolToMolBlock(mol) + "$$$$\n"
    if fmt == "xyz":
        return Chem.MolToXYZBlock(mol)
    if fmt == "pdb":
        return Chem.MolToPDBBlock(mol)
    raise MoleculeError(f"Unknown format '{fmt}'. Use one of: {', '.join(EXPORT_FORMATS)}.")


# ---------------------------------------------------------------- command line

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build a 3D structure from SMILES or a 2D .mol file.")
    parser.add_argument("input", help="a SMILES string, or a .mol/.sdf/.smi file")
    parser.add_argument("-o", "--output", help="output file; format from the extension (.mol .sdf .xyz .pdb)")
    parser.add_argument("--seed", type=int, default=42, help="random seed for the 3D embedding")
    parser.add_argument("--conformers", type=int, default=DEFAULT_CONFORMERS,
                        help=f"how many 3D shapes to try; the lowest-energy one is kept (default {DEFAULT_CONFORMERS})")
    args = parser.parse_args(argv)

    try:
        if Path(args.input).is_file():
            mol = from_file(args.input)
        else:
            mol = from_smiles(args.input)
        result = make_3d(mol, args.seed, args.conformers)
        if args.output:
            fmt = Path(args.output).suffix or ".mol"
            Path(args.output).write_text(result.export(fmt))
        else:
            sys.stdout.write(result.export("mol"))
    except MoleculeError as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1

    info = result.summary()
    energy = "n/a" if info["energy"] is None else f"{info['energy']:.2f} kcal/mol"
    print(
        f"{info['formula']}  MW {info['molecular_weight']:.2f}  "
        f"{info['num_atoms']} atoms  {info['forcefield']} energy {energy}",
        file=sys.stderr,
    )
    if args.output:
        print(f"Saved {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
