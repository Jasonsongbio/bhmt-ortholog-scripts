import os
import subprocess
import pandas as pd
from Bio import SearchIO

# --- CONFIGURATION ---
GENOME_DIR = "genome_list_0106"
QUERY_FILE = "queries/bhmt_query.faa"
RESULTS_DIR = "results"
THREADS = 4

# Create results directory if not exists
os.makedirs(RESULTS_DIR, exist_ok=True)

def run_pipeline():
    summary_data = []

    # Iterate over all genome files in the folder
    for genome_file in os.listdir(GENOME_DIR):
        if not genome_file.endswith((".fasta", ".fa", ".fna")):
            continue

        species_name = os.path.splitext(genome_file)[0]
        genome_path = os.path.join(GENOME_DIR, genome_file)
        
        print(f"--- Processing {species_name} ---")

        # 1. Make BLAST DB (Temporary)
        db_name = os.path.join(RESULTS_DIR, f"{species_name}_db")
        cmd_db = f"makeblastdb -in {genome_path} -dbtype nucl -out {db_name} -logfile /dev/null"
        subprocess.run(cmd_db, shell=True)

        # 2. Run TBLASTN
        blast_out = os.path.join(RESULTS_DIR, f"{species_name}.tblastn")
        cmd_blast = f"tblastn -query {QUERY_FILE} -db {db_name} -out {blast_out} -outfmt 6 -evalue 1e-5 -num_threads {THREADS}"
        subprocess.run(cmd_blast, shell=True)

        # 3. Check BLAST Results (Quick Filter)
        # We look for hits with reasonable identity/length
        try:
            df = pd.read_csv(blast_out, sep="\t", header=None)
            # Columns: 0=qseqid, 1=sseqid, 2=pident, 11=bitscore
            best_hit = df.sort_values(11, ascending=False).iloc[0]
            has_hit = True
            top_pident = best_hit[2]
        except (pd.errors.EmptyDataError, IndexError):
            has_hit = False
            top_pident = 0

        # 4. Run Miniprot (Only if BLAST found something)
        gene_status = "Likely Absent"
        if has_hit:
            gff_out = os.path.join(RESULTS_DIR, f"{species_name}.gff")
            # Run miniprot to check for valid gene structure (introns/exons)
            cmd_miniprot = f"miniprot -I --gff {genome_path} {QUERY_FILE} > {gff_out}"
            subprocess.run(cmd_miniprot, shell=True)
            
            # Simple check: does the GFF contain 'mRNA'?
            if "mRNA" in open(gff_out).read():
                gene_status = "Present (Confirmed Structure)"
            else:
                gene_status = "Fragment/Pseudogene"

        # Log results
        summary_data.append({
            "Species": species_name,
            "TBLASTN_Hit": has_hit,
            "Best_Identity": top_pident,
            "Final_Status": gene_status
        })

    # Save Final Report
    report_df = pd.DataFrame(summary_data)
    report_df.to_csv("FINAL_BHMT_REPORT.csv", index=False)
    print("\n\n=== ANALYSIS COMPLETE ===")
    print(report_df)

if __name__ == "__main__":
    run_pipeline()
