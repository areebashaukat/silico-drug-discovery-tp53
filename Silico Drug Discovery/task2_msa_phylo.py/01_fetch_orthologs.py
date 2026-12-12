import os
import time
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# NCBI Entrez ke rules ke mutabiq apna actual email yahan likhein
Entrez.email = "your_email@example.com"

# Diverse evolutionary taxa se TP53 orthologs (Accession -> Clean Species Label)
ORTHOLOGS = {
    "NP_000537.3": "Homo_sapiens",
    "NP_035770.2": "Mus_musculus",
    "NP_112251.2": "Rattus_norvegicus",
    "NP_001003210.1": "Canis_lupus_familiaris",
    "NP_776306.1": "Bos_taurus",
    "NP_990568.1": "Gallus_gallus",
    "NP_001001809.1": "Xenopus_tropicalis",
    "NP_571402.1": "Danio_rerio",
}


def fetch_orthologs(orthologs_map, output_fasta, delay=0.4):
    records = []
    failed = []

    for acc_id, species_tag in orthologs_map.items():
        try:
            print(f"[Fetching] {species_tag} ({acc_id})...")
            with Entrez.efetch(
                db="protein", id=acc_id, rettype="fasta", retmode="text"
            ) as handle:
                raw_record = SeqIO.read(handle, "fasta")

            clean_seq = str(raw_record.seq).strip().replace("*", "")
            if not clean_seq:
                print(f"[Warning] Empty sequence for {acc_id}")
                failed.append((acc_id, species_tag, "Empty sequence"))
                continue

            clean_record = SeqRecord(
                Seq(clean_seq),
                id=f"{species_tag}_{acc_id}",
                name=f"{species_tag}_{acc_id}",
                description=raw_record.description,
            )
            records.append(clean_record)
            print(f"   -> OK | Length: {len(clean_seq)} aa")
            time.sleep(delay)

        except Exception as exc:
            print(f"[Error] Failed for {acc_id} ({species_tag}): {exc}")
            failed.append((acc_id, species_tag, str(exc)))

    if len(records) < 8:
        raise RuntimeError(
            f"Only {len(records)} sequences fetched; at least 8 are required for Task 2."
        )

    SeqIO.write(records, output_fasta, "fasta")
    print("\n=== STEP 1 COMPLETE ===")
    print(f"Saved {len(records)} orthologs to: {output_fasta}")

    if failed:
        print("Some accessions had issues:")
        for item in failed:
            print("  -", item)


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    out_file = os.path.join(script_dir, "tp53_orthologs.fasta")
    fetch_orthologs(ORTHOLOGS, out_file)