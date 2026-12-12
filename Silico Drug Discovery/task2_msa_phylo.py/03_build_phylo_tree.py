import os
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor


def build_phylogenetic_tree(aln_file, newick_out, ascii_out):
    alignment = AlignIO.read(aln_file, "fasta")
    print(f"Loaded aligned sequences ({len(alignment)}) from: {aln_file}")

    # Protein sequence distance matrix ('identity' or 'blosum62')
    calculator = DistanceCalculator("identity")
    dm = calculator.get_distance(alignment)

    constructor = DistanceTreeConstructor()
    nj_tree = constructor.nj(dm)

    # Root at midpoint for cleaner evolutionary visualization
    nj_tree.root_at_midpoint()

    Phylo.write(nj_tree, newick_out, "newick")

    with open(ascii_out, "w", encoding="utf-8") as f:
        Phylo.draw_ascii(nj_tree, file=f)

    print("\n=== NEIGHBOR-JOINING PHYLOGENETIC TREE (ASCII) ===")
    Phylo.draw_ascii(nj_tree)
    print(f"\nSaved Newick tree to: {newick_out}")
    print(f"Saved ASCII tree to:  {ascii_out}")


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    aligned_path = os.path.join(script_dir, "tp53_aligned.fas")
    newick_path = os.path.join(script_dir, "tp53_nj_tree.nwk")
    ascii_path = os.path.join(script_dir, "tp53_nj_tree_ascii.txt")
    build_phylogenetic_tree(aligned_path, newick_path, ascii_path)
    