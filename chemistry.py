from io import BytesIO
from pathlib import Path
import subprocess
import tempfile

from rdkit import Chem
from rdkit.Chem import (
    AllChem,
    Crippen,
    Descriptors,
    Draw,
    Lipinski,
    rdDepictor,
)


def load_chemdraw_molecules(filename, obabel="obabel"):
    """Read the chemical structures in a ChemDraw CDXML or CDX file."""
    path = Path(filename)
    extension = path.suffix.lower()
    if extension not in (".cdxml", ".cdx"):
        raise ValueError("Expected a ChemDraw .cdxml or .cdx file.")

    # RDKit can read basic CDXML structures directly. CDX support depends on
    # how RDKit was built, so use Open Babel for binary CDX.
    if extension == ".cdxml" and hasattr(Chem, "MolsFromCDXMLFile"):
        try:
            molecules = [
                mol for mol in Chem.MolsFromCDXMLFile(str(path), removeHs=False)
                if mol is not None
            ]
            if molecules:
                return molecules
        except Exception:
            pass

    try:
        result = subprocess.run(
            [str(obabel), f"-i{extension[1:]}", str(path), "-osdf"],
            capture_output=True,
            timeout=60,
        )
    except (FileNotFoundError, subprocess.TimeoutExpired, OSError) as exc:
        raise RuntimeError(
            f"Could not read {path.name} with Open Babel ({obabel}): {exc}"
        ) from exc
    if result.returncode != 0:
        detail = result.stderr.decode("utf-8", errors="replace").strip()
        raise ValueError(detail or f"Open Babel could not read {path.name}.")
    supplier = Chem.ForwardSDMolSupplier(BytesIO(result.stdout), removeHs=False)
    molecules = [mol for mol in supplier if mol is not None]
    if not molecules:
        detail = result.stderr.decode("utf-8", errors="replace").strip()
        raise ValueError(detail or "No readable chemical structures found in the ChemDraw file.")
    return molecules


def load_molecule(filename):
    """
    Load a molecule from an SDF, MOL, MOL2, SMILES, or ChemDraw file.
    """

    filename_lower = str(filename).lower()

    mol = None

    if filename_lower.endswith((".cdxml", ".cdx")):
        mol = load_chemdraw_molecules(filename)[0]

    elif filename_lower.endswith((".sdf", ".sd")):
        supplier = Chem.SDMolSupplier(
            filename,
            removeHs=False,
        )

        for candidate in supplier:
            if candidate is not None:
                mol = candidate
                break

    elif filename_lower.endswith(".mol"):
        mol = Chem.MolFromMolFile(
            filename,
            removeHs=False,
        )

    elif filename_lower.endswith(".mol2"):
        mol = Chem.MolFromMol2File(
            filename,
            removeHs=False,
        )

    elif filename_lower.endswith(".smi"):

        with open(
            filename,
            "r",
            encoding="utf-8",
        ) as handle:

            line = handle.readline().strip()

        if line:
            smiles = line.split()[0]
            mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError(
            "Could not load a valid molecule."
        )

    Chem.SanitizeMol(mol)

    return mol


def prepare_2d(mol):
    """
    Create a clean molecule suitable for
    consistent 2D visualization.
    """

    mol = Chem.Mol(mol)

    try:

        Chem.SanitizeMol(mol)

    except Exception:

        pass

    try:

        mol.RemoveAllConformers()

    except Exception:

        pass

    try:

        rdDepictor.Compute2DCoords(mol)

    except Exception:

        pass

    return mol


def molecule_image(
    mol,
    width=900,
    height=650,
    atom_indices=True,
    bond_indices=False,
):
    """
    Render a molecule as PNG bytes.
    """

    mol = prepare_2d(mol)

    drawer = Draw.MolDraw2DCairo(
        width,
        height,
    )

    options = drawer.drawOptions()

    options.addAtomIndices = atom_indices
    options.addBondIndices = bond_indices

    drawer.DrawMolecule(mol)

    drawer.FinishDrawing()

    return drawer.GetDrawingText()


def molecule_properties(mol):
    """
    Calculate common medicinal chemistry properties.
    """

    mol = Chem.Mol(mol)

    try:

        Chem.SanitizeMol(mol)

    except Exception:

        pass

    return {
        "MW": round(
            Descriptors.MolWt(mol),
            2,
        ),

        "LogP": round(
            Crippen.MolLogP(mol),
            2,
        ),

        "TPSA": round(
            Descriptors.TPSA(mol),
            2,
        ),

        "HBD": int(
            Lipinski.NumHDonors(mol)
        ),

        "HBA": int(
            Lipinski.NumHAcceptors(mol)
        ),

        "RotB": int(
            Lipinski.NumRotatableBonds(mol)
        ),

        "Rings": int(
            Lipinski.RingCount(mol)
        ),
    }


def molecule_to_smiles(mol):
    """
    Generate canonical SMILES.
    """

    return Chem.MolToSmiles(
        mol,
        canonical=True,
    )


def atom_information(mol):
    """
    Return a list describing every atom.
    """

    rows = []

    for atom in mol.GetAtoms():

        rows.append(
            {
                "index": atom.GetIdx(),
                "symbol": atom.GetSymbol(),
                "atomic_number": atom.GetAtomicNum(),
                "aromatic": atom.GetIsAromatic(),
                "degree": atom.GetDegree(),
                "hydrogens": atom.GetTotalNumHs(),
            }
        )

    return rows


def bond_information(mol):
    """
    Return a list describing every bond.
    """

    rows = []

    for bond in mol.GetBonds():

        rows.append(
            {
                "index": bond.GetIdx(),
                "atom_a": bond.GetBeginAtomIdx(),
                "atom_b": bond.GetEndAtomIdx(),
                "type": str(
                    bond.GetBondType()
                ),
                "aromatic": bond.GetIsAromatic(),
            }
        )

    return rows


def write_sdf(mol, filename):
    """
    Save one molecule to SDF.
    """

    writer = Chem.SDWriter(
        str(filename)
    )

    writer.write(mol)

    writer.close()


def write_cdxml(mol, filename, title=None, obabel="obabel"):
    """Export one molecule as an editable ChemDraw CDXML file via Open Babel."""
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)

    molecule = prepare_2d(mol)
    if title:
        molecule.SetProp("_Name", str(title))

    with tempfile.TemporaryDirectory(prefix="autosardock_cdxml_") as temp_dir:
        sdf_path = Path(temp_dir) / "structure.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(molecule)
        writer.close()

        try:
            result = subprocess.run(
                [str(obabel), str(sdf_path), "-O", str(filename)],
                capture_output=True,
                text=True,
                timeout=60,
            )
        except (FileNotFoundError, subprocess.TimeoutExpired, OSError) as exc:
            raise RuntimeError(f"Could not run Open Babel ({obabel}): {exc}") from exc

    if result.returncode != 0 or not filename.exists() or filename.stat().st_size == 0:
        detail = result.stderr.strip() or result.stdout.strip() or "Open Babel did not create a CDXML file."
        raise RuntimeError(detail)

    return filename
