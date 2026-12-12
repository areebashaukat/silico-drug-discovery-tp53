import os
from Bio import SeqIO
from Bio.Blast import NCBIXML

script_dir = os.path.dirname(os.path.abspath(__file__))

input_fasta = os.path.join(script_dir, "human_tp53.fasta")
output_xml = os.path.join(script_dir, "tp53_blast_swissprot.xml")

print("=== STARTING STEP 2: VERIFY BLAST XML ===")

if not os.path.exists(input_fasta):
    raise FileNotFoundError(f"Could not find {input_fasta}.")

record = SeqIO.read(input_fasta, "fasta")
print(f"[Step 1] Loaded query: {record.id} ({len(record.seq)} aa)")

if not os.path.exists(output_xml):
    raise FileNotFoundError(
        f"Could not find {output_xml}. Ensure tp53_blast_swissprot.xml is inside this folder."
    )

with open(output_xml, "r", encoding="utf-8") as handle:
    blast_record = NCBIXML.read(handle)

print(f"[Step 2] Local XML loaded: {output_xml}")
print(f"[Step 2] Alignments found: {len(blast_record.alignments)}")
print("=== STEP 2 COMPLETE ===")