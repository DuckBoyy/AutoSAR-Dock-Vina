from itertools import product as cartesian_product

from rdkit import Chem
from rdkit.Chem import rdChemReactions


LINKER_LIBRARIES = {

    "Simple Linkers": [
        ("methylene", "C"),
        ("ethylene", "CC"),
        ("propylene", "CCC"),
        ("oxygen", "O"),
        ("amine", "N"),
        ("carbonyl", "C=O"),
        ("amide", "NC=O"),
    ],

    "Medicinal Chemistry": [
        ("methylene", "C"),
        ("ethylene", "CC"),
        ("oxygen", "O"),
        ("sulfur", "S"),
        ("amine", "N"),
        ("amide", "NC=O"),
        ("urea", "NC(=O)N"),
        ("ether", "CO"),
    ],
}


REPLACEMENT_LIBRARIES = {

    "Common Heteroatom Replacements": [
        "N",
        "O",
        "S",
    ],

    "Carbon/Nitrogen Scan": [
        "C",
        "N",
    ],

    "Halogen Scan": [
        "F",
        "Cl",
        "Br",
        "I",
    ],
}

SUBSTITUENT_LIBRARIES = {}

# These templates encode connectivity changes only. They do not encode
# catalysts, solvents, temperatures, yields, chemoselectivity, or workups.
REACTION_PRESETS = {
    "Amide coupling": {
        "smarts": "[C:1](=[O:2])-[OD1].[N!H0:3]>>[C:1](=[O:2])[N:3]",
        "reactant_roles": ["Carboxylic acid/carboxylate", "Primary or secondary amine with at least one N-H"],
        "description": "Carboxylic acid derivative + primary or secondary amine → amide.",
    },
    "Suzuki–Miyaura coupling": {
        "smarts": "[c:1][Br,I:2].[c:3][B:4]([O:5])[O:6]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Aryl boronic acid/ester"],
        "description": "Aryl bromide/iodide + aryl boronic acid/ester → biaryl.",
    },
    "Buchwald–Hartwig amination": {
        "smarts": "[c:1][Br,I,Cl:2].[N;!H0:3]>>[c:1][N:3]",
        "reactant_roles": ["Aryl halide", "Primary/secondary amine with N-H"],
        "description": "Aryl halide + primary/secondary amine → aryl C–N bond.",
    },
    "Buchwald–Hartwig C–O coupling (alcohols/phenols)": {
        "smarts": "[c:1][Br,I,Cl:2].[O;H1:3]-[*:4]>>[c:1][O:3]-[*:4]",
        "reactant_roles": ["Aryl halide", "Alcohol/phenol with O-H"],
        "description": "Aryl halide + alcohol or phenol → aryl ether (C–O coupling).",
    },
    "Sonogashira coupling": {
        "smarts": "[c:1][Br,I:2].[C:3]#[CH:4]>>[c:1][C:4]#[C:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Terminal alkyne"],
        "description": "Aryl bromide/iodide + terminal alkyne → aryl-alkyne C–C bond.",
    },
    "Mizoroki–Heck coupling (terminal alkene)": {
        "smarts": "[c:1][Br,I:2].[CH2:3]=[CH:4]-[*:5]>>[c:1][CH:3]=[CH:4]-[*:5]",
        "reactant_roles": ["Aryl bromide/iodide", "Terminal alkene (CH2=CH–R)"],
        "description": "Aryl halide + terminal alkene → substituted alkene; limited to terminal alkenes in this template.",
    },
    "Stille coupling (aryl–aryl)": {
        "smarts": "[c:1][Br,I:2].[c:3][Sn:4]([#6])([#6])[#6]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Aryl organostannane"],
        "description": "Aryl halide + aryl stannane → biaryl.",
    },
    "Negishi coupling (aryl–aryl)": {
        "smarts": "[c:1][Br,I:2].[c:3][Zn:4][Cl,Br,I]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Aryl organozinc halide"],
        "description": "Aryl halide + arylzinc halide → biaryl.",
    },
    "Kumada coupling (aryl–aryl)": {
        "smarts": "[c:1][Br,I:2].[c:3][Mg:4][Cl,Br,I]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Aryl Grignard reagent"],
        "description": "Aryl halide + arylmagnesium halide → biaryl.",
    },
    "Hiyama coupling (aryl–aryl)": {
        "smarts": "[c:1][Br,I:2].[c:3][Si:4]([#6])([#6])[#6]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Aryl organosilane"],
        "description": "Aryl halide + aryl silane → biaryl.",
    },
    "Suzuki–Miyaura C(sp2)–C(sp3) coupling": {
        "smarts": "[c:1][Br,I:2].[C;X4:3][B:4]([O])([O])>>[c:1][C:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Alkyl boronic acid/ester"],
        "description": "Aryl halide + alkyl boronic acid/ester → aryl–alkyl bond.",
    },
    "Chan–Lam N-arylation": {
        "smarts": "[c:1][B:2]([O])([O]).[N;!H0:3]>>[c:1][N:3]",
        "reactant_roles": ["Aryl boronic acid/ester", "N–H amine or nitrogen nucleophile"],
        "description": "Aryl boronic acid/ester + N–H partner → aryl C–N bond.",
    },
    "Chan–Lam O-arylation": {
        "smarts": "[c:1][B:2]([O])([O]).[O;H1:3]-[*:4]>>[c:1][O:3]-[*:4]",
        "reactant_roles": ["Aryl boronic acid/ester", "Alcohol or phenol"],
        "description": "Aryl boronic acid/ester + O–H partner → aryl C–O bond.",
    },
    "Chan–Lam S-arylation": {
        "smarts": "[c:1][B:2]([O])([O]).[S;H1:3]-[*:4]>>[c:1][S:3]-[*:4]",
        "reactant_roles": ["Aryl boronic acid/ester", "Thiol"],
        "description": "Aryl boronic acid/ester + thiol → aryl thioether.",
    },
    "Ullmann C–N coupling": {
        "smarts": "[c:1][Br,I,Cl:2].[N;!H0:3]>>[c:1][N:3]",
        "reactant_roles": ["Aryl halide", "N–H amine or nitrogen nucleophile"],
        "description": "Aryl halide + N–H partner → aryl C–N bond.",
    },
    "Ullmann C–O coupling": {
        "smarts": "[c:1][Br,I,Cl:2].[O;H1:3]-[*:4]>>[c:1][O:3]-[*:4]",
        "reactant_roles": ["Aryl halide", "Alcohol or phenol"],
        "description": "Aryl halide + O–H partner → aryl ether.",
    },
    "Ullmann C–S coupling": {
        "smarts": "[c:1][Br,I,Cl:2].[S;H1:3]-[*:4]>>[c:1][S:3]-[*:4]",
        "reactant_roles": ["Aryl halide", "Thiol"],
        "description": "Aryl halide + thiol → aryl thioether.",
    },
    "Buchwald–Hartwig C–S coupling": {
        "smarts": "[c:1][Br,I,Cl:2].[S;H1:3]-[*:4]>>[c:1][S:3]-[*:4]",
        "reactant_roles": ["Aryl halide", "Thiol"],
        "description": "Aryl halide + thiol → aryl thioether.",
    },
    "Direct arylation (C–H arylation)": {
        "smarts": "[c:1][Br,I:2].[cH:3]>>[c:1][c:3]",
        "reactant_roles": ["Aryl bromide/iodide", "Arene with an aromatic C–H site"],
        "description": "Aryl halide + arene C–H site → biaryl; regioselectivity is not predicted.",
    },
    "CuAAC click reaction (azide + terminal alkyne)": {
        "smarts": "[*:6]-[N:1]=[N+:2]=[N-:3].[*:7]-[C:4]#[CH:5]>>[*:6]-[N+0:1]1[N+0:2]=[N+0:3][C:4]([*:7])=[CH:5]1",
        "reactant_roles": ["Organic azide", "Terminal alkyne"],
        "description": "Organic azide + terminal alkyne -> neutral 1,4-disubstituted 1,2,3-triazole with two explicit double bonds.",
    },
    "Hofmann rearrangement (not a coupling)": {
        "smarts": "[*:1]-[C:2](=[O:3])-[N;H2:4]>>[*:1]-[N:4]",
        "reactant_roles": ["Primary amide"],
        "description": "Primary amide → amine with loss of the carbonyl carbon.",
    },
}


def enumerate_reaction_products(
    reaction_smarts,
    reactant_sets,
    max_products=1000,
):
    """Apply reaction SMARTS to reagent sets and return unique valid products.

    ``reactant_sets`` is a sequence with one entry per reactant template. Each
    entry is a sequence of ``(label, RDKit Mol)`` pairs. Using a one-element
    sequence containing the selected project molecule applies the reaction to
    that molecule; multiple entries produce a Cartesian combinatorial library.
    """
    reaction = rdChemReactions.ReactionFromSmarts(
        str(reaction_smarts).strip()
    )
    if reaction is None:
        raise ValueError("RDKit could not parse the reaction SMARTS.")

    _, errors = reaction.Validate(silent=True)
    if errors:
        raise ValueError(
            f"RDKit found {errors} reaction SMARTS error(s). "
            "Check atom mapping and reaction syntax."
        )
    reactant_count = reaction.GetNumReactantTemplates()
    product_count = reaction.GetNumProductTemplates()
    if product_count != 1:
        raise ValueError(
            "AutoSAR Dock stores one ligand per product. Use reaction SMARTS "
            "with exactly one product template; exclude salts and byproducts."
        )
    if reactant_count != len(reactant_sets):
        raise ValueError(
            f"The reaction has {reactant_count} reactant template(s), but "
            f"{len(reactant_sets)} reactant source(s) were provided."
        )
    if not 1 <= int(max_products) <= 10000:
        raise ValueError("Product limit must be between 1 and 10,000.")

    normalized_sets = []
    for index, entries in enumerate(reactant_sets, start=1):
        valid_entries = []
        for label, molecule in entries:
            if molecule is None:
                continue
            # SDF/MOL imports can contain explicit H atoms. Remove ordinary Hs
            # from this temporary reaction copy so degree-based SMARTS (e.g. OD1)
            # match the same chemistry as an implicit-H SMILES representation.
            reaction_molecule = Chem.RemoveHs(Chem.Mol(molecule))
            valid_entries.append((str(label), reaction_molecule))
        if not valid_entries:
            raise ValueError(f"Reactant {index} has no valid molecules.")
        normalized_sets.append(valid_entries)

    results = []
    seen_smiles = set()
    limit = int(max_products)
    for combination in cartesian_product(*normalized_sets):
        inputs = tuple(molecule for _, molecule in combination)
        try:
            product_sets = reaction.RunReactants(
                inputs,
                maxProducts=max(1, limit - len(results)),
            )
        except Exception as exc:
            raise ValueError(f"RDKit could not run this reaction: {exc}") from exc

        reactant_labels = " + ".join(label for label, _ in combination)
        for product_set in product_sets:
            product_parts = [sanitize_product(part) for part in product_set]
            if not product_parts or any(part is None for part in product_parts):
                continue

            combined = product_parts[0]
            for part in product_parts[1:]:
                combined = Chem.CombineMols(combined, part)
            combined = sanitize_product(combined)
            if combined is None:
                continue

            try:
                for atom in combined.GetAtoms():
                    atom.SetAtomMapNum(0)
                smiles = Chem.MolToSmiles(combined, canonical=True)
            except Exception:
                continue
            if not smiles or smiles in seen_smiles:
                continue
            seen_smiles.add(smiles)
            results.append({
                "reactants": reactant_labels,
                "reactant_labels": [label for label, _ in combination],
                "smiles": smiles,
                "mol": combined,
            })
            if len(results) >= limit:
                return results

    return results


def sanitize_product(mol):
    """
    Sanitize a product while handling common
    aromaticity/kekulization issues.
    """

    mol = Chem.Mol(mol)

    try:

        Chem.SanitizeMol(mol)

        return mol

    except Exception:

        pass

    try:

        for atom in mol.GetAtoms():

            atom.SetIsAromatic(False)

        for bond in mol.GetBonds():

            bond.SetIsAromatic(False)

        Chem.SanitizeMol(mol)

        return mol

    except Exception:

        return None


def linker_library(
    mol,
    atom_a,
    atom_b,
    library_name,
):
    """
    Insert linkers between two selected atoms.

    Atom A and Atom B must already be directly
    connected by a bond.
    """

    if library_name not in LINKER_LIBRARIES:

        raise ValueError(
            f"Unknown linker library: "
            f"{library_name}"
        )

    products = []

    linker_entries = LINKER_LIBRARIES[
        library_name
    ]

    for linker_name, linker_smiles in linker_entries:

        product = insert_linker_between_atoms(
            mol,
            atom_a,
            atom_b,
            linker_smiles,
        )

        if product is not None:

            products.append(
                (
                    linker_name,
                    product,
                )
            )

    return products


def bond_linker_library(
    mol,
    bond_index,
    library_name,
):
    """
    Insert linkers into a selected bond.

    This supports bonds between aromatic atoms,
    including aryl–aryl bonds.
    """

    if bond_index < 0:

        raise ValueError(
            "Bond index cannot be negative."
        )

    if bond_index >= mol.GetNumBonds():

        raise ValueError(
            "Bond index is outside the molecule."
        )

    bond = mol.GetBondWithIdx(
        bond_index
    )

    atom_a = bond.GetBeginAtomIdx()

    atom_b = bond.GetEndAtomIdx()

    return linker_library(
        mol,
        atom_a,
        atom_b,
        library_name,
    )


def insert_linker_between_atoms(
    mol,
    atom_a,
    atom_b,
    linker_smiles,
):
    """
    Remove the bond between atom_a and atom_b,
    then insert a linker fragment.
    """

    if atom_a == atom_b:

        raise ValueError(
            "Atom A and Atom B cannot be the same."
        )

    bond = mol.GetBondBetweenAtoms(
        atom_a,
        atom_b,
    )

    if bond is None:

        raise ValueError(
            "The selected atoms are not "
            "directly connected."
        )

    linker = Chem.MolFromSmiles(
        linker_smiles
    )

    if linker is None:

        return None

    # A drawn linker uses two wildcard atoms as explicit attachment
    # points, for example [*:1]CC[*:2].  Connect the neighboring atoms
    # to the selected core atoms and remove the wildcards.
    attachment_atoms = [
        atom.GetIdx()
        for atom in linker.GetAtoms()
        if atom.GetAtomicNum() == 0
    ]
    if attachment_atoms:
        if len(attachment_atoms) != 2:
            raise ValueError(
                "A drawn linker must contain exactly two wildcard (*) "
                "attachment atoms."
            )
        attachment_neighbors = []
        for attachment_idx in attachment_atoms:
            neighbors = list(linker.GetAtomWithIdx(attachment_idx).GetNeighbors())
            if len(neighbors) != 1:
                raise ValueError(
                    "Each linker wildcard must be connected to exactly one atom."
                )
            attachment_neighbors.append(neighbors[0].GetIdx())

        combined = Chem.CombineMols(Chem.Mol(mol), linker)
        editable = Chem.RWMol(combined)
        linker_offset = mol.GetNumAtoms()
        editable.RemoveBond(atom_a, atom_b)
        editable.AddBond(
            atom_a,
            linker_offset + attachment_neighbors[0],
            Chem.BondType.SINGLE,
        )
        editable.AddBond(
            linker_offset + attachment_neighbors[1],
            atom_b,
            Chem.BondType.SINGLE,
        )
        for attachment_idx in sorted(attachment_atoms, reverse=True):
            editable.RemoveAtom(linker_offset + attachment_idx)
        return sanitize_product(editable.GetMol())

    combined = Chem.CombineMols(
        mol,
        linker,
    )

    editable = Chem.RWMol(
        combined
    )

    editable.RemoveBond(
        atom_a,
        atom_b,
    )

    linker_offset = mol.GetNumAtoms()

    linker_atom_count = linker.GetNumAtoms()

    if linker_atom_count == 0:

        return None

    first_linker_atom = linker_offset

    last_linker_atom = (
        linker_offset
        + linker_atom_count
        - 1
    )

    editable.AddBond(
        atom_a,
        first_linker_atom,
        Chem.BondType.SINGLE,
    )

    editable.AddBond(
        last_linker_atom,
        atom_b,
        Chem.BondType.SINGLE,
    )

    product = editable.GetMol()

    return sanitize_product(
        product
    )


def substituent_library(mol, bond_index, keep_atom, library_name):
    """Replace the fragment across a selected bond with drawn substituents.

    Each library entry is ``(name, smiles)`` and must contain one wildcard
    attachment atom, such as ``[*:1]C(=O)N``.
    """
    libraries = globals().get("SUBSTITUENT_LIBRARIES", {})
    if library_name not in libraries:
        raise ValueError(f"Unknown substituent library: {library_name}")
    if bond_index < 0 or bond_index >= mol.GetNumBonds():
        raise ValueError("Bond index is outside the molecule.")
    bond = mol.GetBondWithIdx(bond_index)
    atom_a, atom_b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if keep_atom not in (atom_a, atom_b):
        raise ValueError("Keep Atom must be one of the selected bond's atoms.")

    products = []
    for name, smiles in libraries[library_name]:
        fragment = Chem.MolFromSmiles(smiles)
        if fragment is None:
            continue
        wildcard = [a.GetIdx() for a in fragment.GetAtoms() if a.GetAtomicNum() == 0]
        if len(wildcard) != 1 or fragment.GetAtomWithIdx(wildcard[0]).GetDegree() != 1:
            raise ValueError(f"Substituent '{name}' must have one terminal wildcard (*) attachment atom.")
        neighbor = fragment.GetAtomWithIdx(wildcard[0]).GetNeighbors()[0].GetIdx()

        indexed = Chem.Mol(mol)
        for atom in indexed.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        core = Chem.RWMol(indexed)
        core.RemoveBond(atom_a, atom_b)
        fragments = Chem.GetMolFrags(core.GetMol(), asMols=True, sanitizeFrags=False)
        keep_map = keep_atom + 1
        retained = next(
            (part for part in fragments if any(a.GetAtomMapNum() == keep_map for a in part.GetAtoms())),
            None,
        )
        if retained is None:
            continue
        core_attachment = next(
            a.GetIdx() for a in retained.GetAtoms() if a.GetAtomMapNum() == keep_map
        )
        for atom in retained.GetAtoms():
            atom.SetAtomMapNum(0)
        combo = Chem.CombineMols(retained, fragment)
        editable = Chem.RWMol(combo)
        offset = retained.GetNumAtoms()
        editable.AddBond(core_attachment, offset + neighbor, Chem.BondType.SINGLE)
        editable.RemoveAtom(offset + wildcard[0])
        product = sanitize_product(editable.GetMol())
        if product is not None:
            products.append((name, product))
    return products


def replacement_library(
    mol,
    atom_index,
    library_name,
):
    """
    Generate single atom replacements.
    """

    if library_name not in REPLACEMENT_LIBRARIES:

        raise ValueError(
            f"Unknown replacement library: "
            f"{library_name}"
        )

    if (
        atom_index < 0
        or atom_index >= mol.GetNumAtoms()
    ):

        raise ValueError(
            "Atom index is outside the molecule."
        )

    products = []

    for symbol in REPLACEMENT_LIBRARIES[
        library_name
    ]:

        product = replace_atom(
            mol,
            atom_index,
            symbol,
        )

        if product is not None:

            products.append(
                (
                    f"{symbol}_replacement",
                    product,
                )
            )

    return products


def replace_atom(
    mol,
    atom_index,
    new_symbol,
):
    """
    Replace one atom with another element.

    The product is sanitized afterward so RDKit
    can determine valid implicit hydrogens and
    aromaticity where possible.
    """

    periodic_table = Chem.GetPeriodicTable()

    atomic_number = (
        periodic_table.GetAtomicNumber(
            new_symbol
        )
    )

    editable = Chem.RWMol(
        Chem.Mol(mol)
    )

    old_atom = editable.GetAtomWithIdx(
        atom_index
    )

    new_atom = Chem.Atom(
        atomic_number
    )

    new_atom.SetFormalCharge(
        old_atom.GetFormalCharge()
    )

    new_atom.SetNoImplicit(
        False
    )

    new_index = editable.AddAtom(
        new_atom
    )

    neighbors = []

    for bond in old_atom.GetBonds():

        if (
            bond.GetBeginAtomIdx()
            == atom_index
        ):

            neighbor = (
                bond.GetEndAtomIdx()
            )

        else:

            neighbor = (
                bond.GetBeginAtomIdx()
            )

        neighbors.append(
            (
                neighbor,
                bond.GetBondType(),
                bond.GetIsAromatic(),
            )
        )

    editable.RemoveAtom(
        atom_index
    )

    adjusted_new_index = new_index - 1

    for neighbor, bond_type, aromatic in neighbors:

        adjusted_neighbor = neighbor

        if neighbor > atom_index:

            adjusted_neighbor -= 1

        editable.AddBond(
            adjusted_new_index,
            adjusted_neighbor,
            bond_type,
        )

        new_bond = editable.GetBondBetweenAtoms(
            adjusted_new_index,
            adjusted_neighbor,
        )

        if new_bond is not None:

            new_bond.SetIsAromatic(
                aromatic
            )

    product = editable.GetMol()

    return sanitize_product(
        product
    )


def delete_atom(
    mol,
    atom_index,
):
    """
    Delete a single atom.

    Note:
    This is most useful for terminal or simple
    substituent atoms. Removing a central atom
    may split the molecule into fragments.
    """

    if (
        atom_index < 0
        or atom_index >= mol.GetNumAtoms()
    ):

        raise ValueError(
            "Atom index is outside the molecule."
        )

    editable = Chem.RWMol(
        Chem.Mol(mol)
    )

    editable.RemoveAtom(
        atom_index
    )

    product = editable.GetMol()

    return sanitize_product(
        product
    )


def delete_functional_group(
    mol,
    bond_index,
    keep_atom,
):
    """
    Break a selected bond and retain the
    molecular component containing keep_atom.

    The opposite fragment is deleted.
    """

    if (
        bond_index < 0
        or bond_index >= mol.GetNumBonds()
    ):

        raise ValueError(
            "Bond index is outside the molecule."
        )

    bond = mol.GetBondWithIdx(
        bond_index
    )

    atom_a = bond.GetBeginAtomIdx()

    atom_b = bond.GetEndAtomIdx()

    if keep_atom not in [
        atom_a,
        atom_b,
    ]:

        raise ValueError(
            "Keep Atom must be one of the "
            "two atoms in the selected bond."
        )

    editable = Chem.RWMol(
        Chem.Mol(mol)
    )

    editable.RemoveBond(
        atom_a,
        atom_b,
    )

    broken = editable.GetMol()

    fragments = Chem.GetMolFrags(
        broken,
        asMols=True,
        sanitizeFrags=False,
    )

    for fragment in fragments:

        atom_map = [
            atom.GetAtomMapNum()
            for atom in fragment.GetAtoms()
        ]

        if atom_map:
            pass

    # Determine the component containing
    # the original keep atom by assigning
    # temporary atom map numbers.

    indexed = Chem.Mol(mol)

    for atom in indexed.GetAtoms():

        atom.SetAtomMapNum(
            atom.GetIdx() + 1
        )

    editable = Chem.RWMol(
        indexed
    )

    editable.RemoveBond(
        atom_a,
        atom_b,
    )

    broken = editable.GetMol()

    fragments = Chem.GetMolFrags(
        broken,
        asMols=True,
        sanitizeFrags=False,
    )

    keep_map_number = (
        keep_atom + 1
    )

    for fragment in fragments:

        maps = {
            atom.GetAtomMapNum()
            for atom in fragment.GetAtoms()
        }

        if keep_map_number in maps:

            for atom in fragment.GetAtoms():

                atom.SetAtomMapNum(0)

            return sanitize_product(
                fragment
            )

    return None
