import os
from Bio import Entrez, SeqIO

Entrez.email = "your_email@example.com"
accession_id = "NP_000537.3"

# Save right inside the same folder as this script
script_dir = os.path.dirname(os.path.abspath(__file__))
output_fasta = os.path.join(script_dir, "human_tp53.fasta")

if not os.path.exists(output_fasta):
    print("Fetching Human TP53 protein sequence from NCBI...")
    with Entrez.efetch(
        db="protein",
        id=accession_id,
        rettype="fasta",
        retmode="text"
    ) as handle:
        fasta_data = handle.read()

    with open(output_fasta, "w") as out_file:
        out_file.write(fasta_data)
    print(f"Saved sequence to {output_fasta}")
else:
    print(f"{output_fasta} already exists. Skipping download.")

record = SeqIO.read(output_fasta, "fasta")
print(f"Record ID: {record.id}")
print(f"Sequence Length: {len(record.seq)} amino acids")
print(f"First 60 amino acids: {record.seq[:60]}")