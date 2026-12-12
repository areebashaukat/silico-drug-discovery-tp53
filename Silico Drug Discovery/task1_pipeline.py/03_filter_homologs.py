import csv
import os
from Bio.Blast import NCBIXML

script_dir = os.path.dirname(os.path.abspath(__file__))
input_xml = os.path.join(script_dir, "tp53_blast_swissprot.xml")
output_tsv = os.path.join(script_dir, "filtered_homologs.tsv")

E_VALUE_CUTOFF = 1e-5
IDENTITY_CUTOFF = 60.0

print("=== STARTING STEP 3: FILTER HOMOLOGS ===")

if not os.path.exists(input_xml):
    raise FileNotFoundError(f"Could not find {input_xml}.")

filtered_hits = []

with open(input_xml, "r", encoding="utf-8") as handle:
    blast_record = NCBIXML.read(handle)

for alignment in blast_record.alignments:
    for hsp in alignment.hsps:
        identity_pct = (hsp.identities / hsp.align_length) * 100.0 if hsp.align_length else 0.0
        if hsp.expect < E_VALUE_CUTOFF and identity_pct > IDENTITY_CUTOFF:
            filtered_hits.append(
                {
                    "hit_id": alignment.hit_id,
                    "hit_def": alignment.hit_def,
                    "e_value": f"{hsp.expect:.2e}",
                    "identity_pct": f"{identity_pct:.2f}",
                    "align_length": hsp.align_length,
                    "score": hsp.score,
                }
            )

with open(output_tsv, "w", newline="", encoding="utf-8") as tsv_file:
    fieldnames = ["hit_id", "hit_def", "e_value", "identity_pct", "align_length", "score"]
    writer = csv.DictWriter(tsv_file, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(filtered_hits)

print(f"[Step 3] Total alignments inspected: {len(blast_record.alignments)}")
print(f"[Step 3] Filtered hits (E-value < {E_VALUE_CUTOFF}, identity > {IDENTITY_CUTOFF}%): {len(filtered_hits)}")
print(f"[Step 3] Saved results to: {output_tsv}")
print("=== STEP 3 COMPLETE ===")