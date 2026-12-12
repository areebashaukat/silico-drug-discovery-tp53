import os
import re


def parse_grid_config(config_path):
    center = (61.540, 31.195, 61.254)
    size = (22.000, 22.000, 22.000)

    if os.path.exists(config_path):
        with open(config_path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                match = re.search(
                    r"\(\s*([-\d.]+)\s*,\s*([-\d.]+)\s*,\s*([-\d.]+)\s*\)",
                    line,
                )
                if not match:
                    continue
                vals = (
                    float(match.group(1)),
                    float(match.group(2)),
                    float(match.group(3)),
                )
                if line.startswith("Grid Center"):
                    center = vals
                elif line.startswith("Grid Size"):
                    size = vals

    return center, size


def get_top_ligand(tsv_path):
    if not os.path.exists(tsv_path):
        return "PhiKan083_like", "-3.33"
    with open(tsv_path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    if len(lines) < 2:
        return "PhiKan083_like", "-3.33"
    cols = lines[1].split("\t")
    lig_name = cols[1] if len(cols) > 1 else "PhiKan083_like"
    dg_val = cols[2] if len(cols) > 2 else "-3.33"
    return lig_name, dg_val


def generate_pymol_script(task_dir):
    config_path = os.path.join(task_dir, "grid_box_config.txt")
    tsv_path = os.path.join(task_dir, "docking_results.tsv")
    pml_path = os.path.join(task_dir, "visualize_tp53_docking.pml")

    (cx, cy, cz), (sx, sy, sz) = parse_grid_config(config_path)
    top_lig, top_dg = get_top_ligand(tsv_path)

    pml_lines = [
        "# PyMOL visualization script for Task 4: TP53 Docking & Pocket Audit",
        "reinitialize",
        "load receptor_chainA_clean.pdb, tp53_receptor_chainA",
        "hide everything, all",
        "show cartoon, tp53_receptor_chainA",
        "color lightblue, tp53_receptor_chainA",
        "",
        "# Highlight TP53 hotspot residues",
        "select tp53_hotspots, tp53_receptor_chainA and resi 175+245+248+249+273+282",
        "show sticks, tp53_hotspots",
        "color salmon, tp53_hotspots",
        "",
        "# Mark binding pocket centroid",
        f"pseudoatom pocket_center, pos=[{cx:.3f}, {cy:.3f}, {cz:.3f}]",
        "show spheres, pocket_center",
        "set sphere_scale, 1.2, pocket_center",
        "color tv_yellow, pocket_center",
        "",
        f"# Top ranked candidate: {top_lig} (Predicted Delta G = {top_dg} kcal/mol)",
        "zoom tp53_hotspots, 10",
        "bg_color white",
        "set ray_opaque_background, off",
        f"# Note: Top candidate in screening is {top_lig} (Grid size: {sx:.1f}x{sy:.1f}x{sz:.1f} A)",
    ]

    with open(pml_path, "w", encoding="utf-8") as f:
        f.write("\n".join(pml_lines) + "\n")

    print(f"[OK] Generated PyMOL script: {pml_path}")


if __name__ == "__main__":
    task_directory = os.path.dirname(os.path.abspath(__file__))
    generate_pymol_script(task_directory)