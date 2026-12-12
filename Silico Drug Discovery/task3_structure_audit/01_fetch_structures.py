import os
import urllib.error
import urllib.request
from Bio.PDB import PDBList


def download_alphafold_pdb(uniprot_id, out_path):
    # Try v6 first (current standard in 2026), fallback to v4 if needed
    candidate_urls = [
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v6.pdb",
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb",
    ]
    for url in candidate_urls:
        try:
            urllib.request.urlretrieve(url, out_path)
            print(f"[OK] Saved AlphaFold DB model from: {url}")
            return
        except urllib.error.HTTPError as exc:
            print(f"[Info] {url} returned HTTP {exc.code}, trying next...")
    raise RuntimeError(f"Could not download AlphaFold PDB for {uniprot_id}")


def fetch_tp53_structures(out_dir):
    os.makedirs(out_dir, exist_ok=True)

    # 1. Experimental crystal structure from RCSB PDB (1TUP: Human p53 core domain + DNA)
    pdb_id = "1TUP"
    pdbl = PDBList()
    downloaded_path = pdbl.retrieve_pdb_file(pdb_id, pdir=out_dir, file_format="pdb")
    pdb_clean_path = os.path.join(out_dir, f"{pdb_id.lower()}.pdb")
    if os.path.exists(downloaded_path) and downloaded_path != pdb_clean_path:
        os.replace(downloaded_path, pdb_clean_path)
    print(f"[OK] Saved RCSB PDB structure: {pdb_clean_path}")

    # 2. AlphaFold predicted full-length human TP53 structure (UniProt P04637)
    af_path = os.path.join(out_dir, "AF-P04637-F1.pdb")
    download_alphafold_pdb("P04637", af_path)


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fetch_tp53_structures(script_dir)
    