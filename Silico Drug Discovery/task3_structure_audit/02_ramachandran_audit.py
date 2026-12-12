import math
import os
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser, PPBuilder


def classify_region(phi_deg, psi_deg, resname):
    """Standard broad Ramachandran region classification in degrees."""
    if resname == "GLY":
        return "Allowed (Glycine)"
    if resname == "PRO":
        if -85.0 <= phi_deg <= -35.0 and (-70.0 <= psi_deg <= 170.0):
            return "Favored (Proline)"
        return "Allowed (Proline)"

    # General non-Gly/non-Pro residues: alpha-helical & beta-sheet regions
    in_alpha = (-120.0 <= phi_deg <= -30.0) and (-90.0 <= psi_deg <= -15.0)
    in_beta = (-175.0 <= phi_deg <= -50.0) and (80.0 <= psi_deg <= 180.0)
    if in_alpha or in_beta:
        return "Favored"

    in_allowed = (-180.0 <= phi_deg <= 180.0) and (-180.0 <= psi_deg <= 180.0)
    # Tighter allowed envelope around core secondary structure basins
    near_alpha = (-150.0 <= phi_deg <= -20.0) and (-110.0 <= psi_deg <= 20.0)
    near_beta = (-180.0 <= phi_deg <= -35.0) and (50.0 <= psi_deg <= 180.0)
    left_handed = (25.0 <= phi_deg <= 95.0) and (-20.0 <= psi_deg <= 70.0)
    if in_allowed and (near_alpha or near_beta or left_handed):
        return "Allowed"

    return "Outlier"


def compute_dihedrals(pdb_path, struct_id):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(struct_id, pdb_path)
    ppb = PPBuilder()

    records = []
    for model in structure:
        for chain in model:
            for pp in ppb.build_peptides(chain):
                phi_psi_list = pp.get_phi_psi_list()
                for res, (phi, psi) in zip(pp, phi_psi_list):
                    if phi is None or psi is None:
                        continue
                    phi_deg = math.degrees(phi)
                    psi_deg = math.degrees(psi)
                    resname = res.get_resname().strip()
                    region = classify_region(phi_deg, psi_deg, resname)
                    records.append(
                        {
                            "chain": chain.id,
                            "resseq": res.get_id()[1],
                            "resname": resname,
                            "phi": phi_deg,
                            "psi": psi_deg,
                            "region": region,
                        }
                    )
        break  # First model only (standard for X-ray / AlphaFold single-model audit)
    return records


def audit_and_plot(pdb_path, label, out_dir):
    records = compute_dihedrals(pdb_path, label)
    total = len(records)

    favored = sum(1 for r in records if r["region"].startswith("Favored"))
    allowed = sum(1 for r in records if r["region"].startswith("Allowed"))
    outliers = sum(1 for r in records if r["region"] == "Outlier")

    fav_pct = (favored / total * 100.0) if total else 0.0
    all_pct = (allowed / total * 100.0) if total else 0.0
    out_pct = (outliers / total * 100.0) if total else 0.0

    report_lines = [
        f"=== RAMACHANDRAN STEREochemical AUDIT: {label} ===",
        f"PDB File: {os.path.basename(pdb_path)}",
        f"Evaluated non-terminal residues (with valid phi/psi): {total}",
        f"Favored:  {favored} ({fav_pct:.2f}%)",
        f"Allowed:  {allowed} ({all_pct:.2f}%)",
        f"Outliers: {outliers} ({out_pct:.2f}%)",
        "",
        "--- Sample Outliers (up to 15) ---",
    ]

    outlier_rows = [r for r in records if r["region"] == "Outlier"][:15]
    if outlier_rows:
        for r in outlier_rows:
            report_lines.append(
                f"  Chain {r['chain']} | {r['resname']} {r['resseq']}: "
                f"phi={r['phi']:.1f} deg, psi={r['psi']:.1f} deg"
            )
    else:
        report_lines.append("  None")

    report_path = os.path.join(out_dir, f"{label}_ramachandran_audit.txt")
    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(report_lines) + "\n")

    # Generate Ramachandran Plot
    fig, ax = plt.subplots(figsize=(7, 6))
    for reg_name, marker, color, alpha in [
        ("Favored", "o", "#2b8cbe", 0.55),
        ("Favored (Proline)", "o", "#2b8cbe", 0.55),
        ("Allowed", "^", "#74a9cf", 0.65),
        ("Allowed (Glycine)", "s", "#41ab5d", 0.65),
        ("Allowed (Proline)", "^", "#74a9cf", 0.65),
        ("Outlier", "x", "#d7301f", 0.85),
    ]:
        xs = [r["phi"] for r in records if r["region"] == reg_name]
        ys = [r["psi"] for r in records if r["region"] == reg_name]
        if xs:
            ax.scatter(xs, ys, c=color, marker=marker, s=18, alpha=alpha, label=reg_name)

    ax.axhline(0, color="gray", lw=0.6, ls="--")
    ax.axvline(0, color="gray", lw=0.6, ls="--")
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xlabel(r"$\phi$ (Phi, degrees)")
    ax.set_ylabel(r"$\psi$ (Psi, degrees)")
    ax.set_title(f"Ramachandran Plot — {label} (n={total})")
    ax.grid(True, linestyle=":", alpha=0.4)

    # Deduplicate legend entries
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), loc="upper right", fontsize=8)

    plot_path = os.path.join(out_dir, f"{label}_ramachandran_plot.png")
    plt.tight_layout()
    plt.savefig(plot_path, dpi=300)
    plt.close(fig)

    print("\n" + "\n".join(report_lines))
    print(f"[OK] Saved plot: {plot_path}")


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    pdb_1tup = os.path.join(script_dir, "1tup.pdb")
    pdb_af = os.path.join(script_dir, "AF-P04637-F1-model_v6.pdb")

    if os.path.exists(pdb_1tup):
        audit_and_plot(pdb_1tup, "1TUP_experimental", script_dir)
    if os.path.exists(pdb_af):
        audit_and_plot(pdb_af, "AF_P04637_alphafold", script_dir)