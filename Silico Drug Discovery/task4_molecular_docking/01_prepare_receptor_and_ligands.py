import os
from Bio.PDB import PDBParser, PDBIO, Select

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False


class ProteinChainSelect(Select):
    """Keep only standard amino acid residues from a single chain (default Chain A)."""

    def __init__(self, chain_id="A"):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        # Standard residues have blank hetero flag ' '
        return residue.id[0] == " "


def clean_receptor_and_pocket(pdb_in_path, out_dir, chain_id="A"):
    os.makedirs(out_dir, exist_ok=True)
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("tp53_receptor", pdb_in_path)

    clean_pdb_path = os.path.join(out_dir, f"receptor_chain{chain_id}_clean.pdb")
    io = PDBIO()
    io.set_structure(structure)
    io.save(clean_pdb_path, ProteinChainSelect(chain_id=chain_id))

    # Compute center around key TP53 hotspot residues if present in cleaned chain
    hotspot_resseqs = {175, 245, 248, 249, 273, 282}
    hotspot_coords = []
    all_coords = []

    cleaned_struct = parser.get_structure("clean_rec", clean_pdb_path)
    for model in cleaned_struct:
        for chain in model:
            for res in chain:
                resseq = res.get_id()[1]
                for atom in res:
                    coord = atom.get_coord()
                    all_coords.append(coord)
                    if resseq in hotspot_resseqs:
                        hotspot_coords.append(coord)
        break

    target_coords = hotspot_coords if hotspot_coords else all_coords
    if not target_coords:
        raise RuntimeError("No atomic coordinates found in cleaned receptor.")

    cx = sum(c[0] for c in target_coords) / len(target_coords)
    cy = sum(c[1] for c in target_coords) / len(target_coords)
    cz = sum(c[2] for c in target_coords) / len(target_coords)

    grid_info = [
        "=== DOCKING RECEPTOR & GRID BOX PARAMETERS ===",
        f"Source Structure: {os.path.basename(pdb_in_path)} (Chain {chain_id})",
        f"Cleaned Receptor PDB: {os.path.basename(clean_pdb_path)}",
        f"Hotspot residues used for center: {sorted(hotspot_resseqs) if hotspot_coords else 'Full Chain Fallback'}",
        f"Grid Center (X, Y, Z): ({cx:.3f}, {cy:.3f}, {cz:.3f})",
        "Grid Size   (X, Y, Z): (22.000, 22.000, 22.000) Angstroms",
        "Exhaustiveness: 8",
    ]

    grid_path = os.path.join(out_dir, "grid_box_config.txt")
    with open(grid_path, "w", encoding="utf-8") as f:
        f.write("\n".join(grid_info) + "\n")

    print("[OK] Cleaned receptor saved:", clean_pdb_path)
    print("\n".join(grid_info))
    return clean_pdb_path


def prepare_ligands_sdf(out_dir):
    ligands_dir = os.path.join(out_dir, "ligands")
    os.makedirs(ligands_dir, exist_ok=True)

    # Example small-molecule candidates associated with TP53 modulation/screening
    candidates = {
        "PhiKan083_like": "CC(C)N1CCN(CC1)C(=O)CNc2ccc(cc2)Cl",
        "PK7088_like": "Cc1ccc(cc1)NC(=O)c2ccncc2",
        "PRIMA1_analog": "O=C1CCCN1C2CC2",
        "Control_Benzamide": "c1ccc(cc1)C(=O)N",
    }

    if not HAS_RDKIT:
        print("[Info] RDKit not installed; writing ligand SMILES table only.")
        smi_path = os.path.join(ligands_dir, "candidate_ligands.smi")
        with open(smi_path, "w", encoding="utf-8") as f:
            for name, smi in candidates.items():
                f.write(f"{smi}\t{name}\n")
        return

    for name, smi in candidates.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"[Warn] Invalid SMILES for {name}: {smi}")
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        res = AllChem.EmbedMolecule(mol, params)
        if res == 0:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
        sdf_path = os.path.join(ligands_dir, f"{name}.sdf")
        writer = Chem.SDWriter(sdf_path)
        writer.write(mol)
        writer.close()
        print(f"[OK] Prepared 3D ligand SDF: {sdf_path}")


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_root = os.path.dirname(script_dir)
    pdb_1tup = os.path.join(project_root, "task3_structure_audit", "1tup.pdb")

    if not os.path.exists(pdb_1tup):
        raise FileNotFoundError(f"Could not find 1tup.pdb at: {pdb_1tup}")

    clean_receptor_and_pocket(pdb_1tup, script_dir, chain_id="A")
    prepare_ligands_sdf(script_dir)