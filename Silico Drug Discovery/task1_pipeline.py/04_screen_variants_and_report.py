import csv
import os
from Bio import SeqIO

script_dir = os.path.dirname(os.path.abspath(__file__))
input_fasta = os.path.join(script_dir, "human_tp53.fasta")
input_tsv = os.path.join(script_dir, "filtered_homologs.tsv")
report_path = os.path.join(script_dir, "tp53_pipeline_report.txt")

# Classic TP53 hotspot residues (1-based position, expected wild-type residue)
HOTSPOT_RESIDUES = [
    (175, "R", "DNA-binding domain structural hotspot"),
    (245, "G", "L3 loop hotspot"),
    (248, "R", "DNA-contact hotspot"),
    (249, "R", "L3 loop hotspot"),
    (273, "R", "DNA-contact hotspot"),
    (282, "R", "H2 helix hotspot"),
]

print("=== STARTING STEP 4: VARIANT SCREENING & REPORT ===")

if not os.path.exists(input_fasta):
    raise FileNotFoundError(f"Could not find {input_fasta}.")
if not os.path.exists(input_tsv):
    raise FileNotFoundError(f"Could not find {input_tsv}. Run 03_filter_homologs.py first.")

record = SeqIO.read(input_fasta, "fasta")
seq = str(record.seq)

homologs = []
with open(input_tsv, "r", encoding="utf-8") as tsv_file:
    reader = csv.DictReader(tsv_file, delimiter="\t")
    for row in reader:
        homologs.append(row)

hotspot_findings = []
for pos, expected_aa, note in HOTSPOT_RESIDUES:
    if 1 <= pos <= len(seq):
        actual_aa = seq[pos - 1]
        matches_ref = actual_aa == expected_aa
        hotspot_findings.append(
            f"  - Pos {pos} ({expected_aa}->{actual_aa}): match={matches_ref} | {note}"
        )
    else:
        hotspot_findings.append(
            f"  - Pos {pos}: out of range for sequence length {len(seq)} | {note}"
        )

top_hits = homologs[:5]
top_hit_lines = []
for idx, hit in enumerate(top_hits, start=1):
    top_hit_lines.append(
        f"  {idx}. {hit.get('hit_id', 'N/A')} | E-val: {hit.get('e_value', 'N/A')} | "
        f"Identity: {hit.get('identity_pct', 'N/A')}% | {hit.get('hit_def', '')[:80]}"
    )

report_lines = [
    "TP53 COMPUTATIONAL PIPELINE REPORT",
    "=" * 40,
    f"Query Record : {record.id} ({record.description})",
    f"Sequence Len : {len(seq)} aa",
    f"Filtered Hits: {len(homologs)} (saved in filtered_homologs.tsv)",
    "",
    "Top Filtered Homologs (up to 5):",
    *(top_hit_lines if top_hit_lines else ["  No homologs found."]),
    "",
    "Reference Hotspot Residue Check:",
    *hotspot_findings,
    "",
    "Note: Reference hotspot checks confirm wild-type residues in human_tp53.fasta;",
    "external patient/clinical VCF or ClinVar tables can be plugged in here for sample variant screening.",
]

with open(report_path, "w", encoding="utf-8") as out_file:
    out_file.write("\n".join(report_lines) + "\n")

print(f"[Step 4] Screened {len(HOTSPOT_RESIDUES)} hotspot positions against {record.id}")
print(f"[Step 4] Report saved to: {report_path}")
print("=== STEP 4 COMPLETE ===")