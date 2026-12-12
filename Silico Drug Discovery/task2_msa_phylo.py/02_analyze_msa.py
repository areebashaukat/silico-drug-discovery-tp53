import os
from collections import Counter
from Bio import AlignIO


def analyze_alignment(aln_file, report_file):
    alignment = AlignIO.read(aln_file, "fasta")
    num_seqs = len(alignment)
    aln_len = alignment.get_alignment_length()

    print(f"Loaded alignment: {aln_file}")
    print(f"Sequences: {num_seqs} | Alignment length: {aln_len} columns")

    conserved_cols = []  # 100% identical across all non-gap sequences (or all 8)
    strict_invariant = []  # 100% identical across all 8 sequences (no gaps)
    highly_conserved = []  # >= 75% identity in non-gap positions

    for col_idx in range(aln_len):
        col = alignment[:, col_idx]
        non_gaps = [aa for aa in col if aa != "-"]
        if not non_gaps:
            continue

        counts = Counter(non_gaps)
        top_aa, top_count = counts.most_common(1)[0]
        frac_all = top_count / num_seqs
        frac_nongap = top_count / len(non_gaps)

        # Strict invariant: same amino acid in ALL sequences with zero gaps
        if len(non_gaps) == num_seqs and len(counts) == 1:
            strict_invariant.append((col_idx + 1, top_aa))

        # Fully conserved among present residues (100% of non-gap)
        if frac_nongap == 1.0 and len(non_gaps) >= 2:
            conserved_cols.append((col_idx + 1, top_aa, len(non_gaps), num_seqs))

        # Strongly conserved (>= 75% across all sequences)
        if frac_all >= 0.75:
            highly_conserved.append((col_idx + 1, top_aa, round(frac_all * 100, 1)))

    # Find contiguous conserved blocks (>= 3 residues within a 4-column window)
    conserved_positions_set = {pos for pos, _, _, _ in conserved_cols}
    motifs = []
    start = None
    prev = None
    for pos in sorted(conserved_positions_set):
        if start is None:
            start = prev = pos
        elif pos - prev <= 2:
            prev = pos
        else:
            if prev - start + 1 >= 3:
                motifs.append((start, prev))
            start = prev = pos
    if start is not None and prev - start + 1 >= 3:
        motifs.append((start, prev))

    lines = [
        "=== MSA CONSERVATION & MOTIF SUMMARY ===",
        f"Alignment file: {os.path.basename(aln_file)}",
        f"Total sequences: {num_seqs}",
        f"Total alignment length: {aln_len}",
        f"Strict invariant columns (100% across all {num_seqs}, no gaps): {len(strict_invariant)}",
        f"100% conserved among non-gap residues: {len(conserved_cols)}",
        f"High conservation (>=75% of all sequences): {len(highly_conserved)}",
        "",
        "--- Strict Invariant Residues (Col_1based: AA) ---",
        ", ".join(f"{pos}:{aa}" for pos, aa in strict_invariant[:40]) or "None",
        "",
        "--- Conserved Regions / Motif Windows (Start-End in Alignment) ---",
    ]

    if motifs:
        for s, e in motifs:
            seq_slice = "".join(
                alignment[0, i] if alignment[0, i] != "-" else "."
                for i in range(s - 1, e)
            )
            lines.append(f"  Cols {s}-{e} (Human ref slice: {seq_slice})")
    else:
        lines.append("  No contiguous >=3-residue conserved blocks found.")

    report_text = "\n".join(lines)
    with open(report_file, "w", encoding="utf-8") as f:
        f.write(report_text + "\n")

    print("\n" + report_text)
    print(f"\nSaved summary to: {report_file}")


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    aligned_path = os.path.join(script_dir, "tp53_aligned.fas")
    out_report = os.path.join(script_dir, "msa_conservation_report.txt")
    analyze_alignment(aligned_path, out_report)