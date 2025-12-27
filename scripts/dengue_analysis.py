#!/usr/bin/env python3
"""
Simple Bioinformatics Project: Dengue Virus NS1 Protein Sequence Analysis
This script downloads Dengue virus NS1 protein sequences and performs alignment
"""

# Import required libraries from Biopython
from Bio import Entrez, SeqIO
from Bio.Align.Applications import ClustalwCommandline
from Bio import AlignIO
import os

# ============================================================================
# STEP 1: Configure NCBI Entrez (required for downloading sequences)
# ============================================================================
# Always tell NCBI who you are when using their services
Entrez.email = "your.email@example.com"  # Replace with your email

# ============================================================================
# STEP 2: Define the sequences we want to download
# ============================================================================
# These are NCBI protein accession numbers for Dengue virus NS1 proteins
# NS1 is a non-structural protein important for viral replication
accession_numbers = [
    "YP_001531173.1",  # Dengue virus type 1 NS1 protein
    "NP_056776.2",     # Dengue virus type 2 NS1 protein
    "YP_001621843.1",  # Dengue virus type 3 NS1 protein
    "NP_073286.1",     # Dengue virus type 4 NS1 protein
]

print("=" * 70)
print("Dengue Virus NS1 Protein Sequence Analysis")
print("=" * 70)

# ============================================================================
# STEP 3: Download sequences from NCBI
# ============================================================================
print("\nStep 1: Downloading sequences from NCBI...")

# Create a list to store our downloaded sequences
sequences = []

# Loop through each accession number and download the sequence
for accession in accession_numbers:
    try:
        print(f"  Downloading {accession}...")

        # efetch is the NCBI function to retrieve records
        # db="protein" specifies we want protein sequences
        # rettype="fasta" means we want the sequence in FASTA format
        handle = Entrez.efetch(
            db="protein",           # Database to search
            id=accession,          # The accession number
            rettype="fasta",       # Return format
            retmode="text"         # Return as text
        )

        # Read the sequence using SeqIO (Sequence Input/Output)
        record = SeqIO.read(handle, "fasta")
        handle.close()

        # Add the sequence to our list
        sequences.append(record)
        print(f"    Successfully downloaded: {record.description[:60]}...")

    except Exception as e:
        print(f"    Error downloading {accession}: {e}")

print(f"\nTotal sequences downloaded: {len(sequences)}")

# ============================================================================
# STEP 4: Save sequences to a FASTA file
# ============================================================================
print("\nStep 2: Saving sequences to file...")

# Define the output file path
output_fasta = "../data/dengue_ns1_sequences.fasta"

# Write all sequences to a single FASTA file
with open(output_fasta, "w") as output_handle:
    SeqIO.write(sequences, output_handle, "fasta")

print(f"  Sequences saved to: {output_fasta}")

# ============================================================================
# STEP 5: Display basic information about the sequences
# ============================================================================
print("\nStep 3: Sequence Information:")
print("-" * 70)

for i, seq in enumerate(sequences, 1):
    print(f"\nSequence {i}:")
    print(f"  ID: {seq.id}")
    print(f"  Description: {seq.description}")
    print(f"  Length: {len(seq.seq)} amino acids")
    print(f"  First 50 amino acids: {seq.seq[:50]}...")

# ============================================================================
# STEP 6: Perform Multiple Sequence Alignment
# ============================================================================
print("\n" + "=" * 70)
print("Step 4: Performing Multiple Sequence Alignment")
print("=" * 70)

# Note: This section uses ClustalW for alignment
# ClustalW must be installed on your system separately
# Installation instructions are in the README file

try:
    # Define paths for alignment
    input_file = output_fasta
    output_file = "../results/dengue_ns1_alignment.aln"

    # Create ClustalW command
    # ClustalW is a popular tool for multiple sequence alignment
    clustalw_cmd = ClustalwCommandline(
        "clustalw",            # The command name (might be 'clustalw2' on some systems)
        infile=input_file,     # Input FASTA file
        outfile=output_file,   # Output alignment file
        outorder="input"       # Keep sequences in input order
    )

    print(f"\nRunning ClustalW alignment...")
    print(f"Command: {clustalw_cmd}")

    # Execute the alignment
    stdout, stderr = clustalw_cmd()

    print("\nAlignment completed!")
    print(f"Alignment saved to: {output_file}")

    # ========================================================================
    # STEP 7: Read and display the alignment
    # ========================================================================
    print("\nStep 5: Reading alignment results...")

    # Read the alignment file
    alignment = AlignIO.read(output_file, "clustal")

    print(f"\nAlignment contains {len(alignment)} sequences")
    print(f"Alignment length: {alignment.get_alignment_length()} positions")

    print("\n" + "=" * 70)
    print("Alignment Preview (first 80 positions):")
    print("=" * 70)
    print(alignment[:, :80])  # Show first 80 positions

    # Calculate some basic statistics
    print("\n" + "=" * 70)
    print("Simple Identity Analysis:")
    print("=" * 70)

    # Compare first sequence with others
    reference_seq = str(alignment[0].seq)

    for i in range(1, len(alignment)):
        compare_seq = str(alignment[i].seq)

        # Count identical positions
        identical = sum(1 for a, b in zip(reference_seq, compare_seq) if a == b)
        identity_percent = (identical / len(reference_seq)) * 100

        print(f"\nSequence 1 vs Sequence {i+1}:")
        print(f"  Identical positions: {identical}/{len(reference_seq)}")
        print(f"  Identity: {identity_percent:.2f}%")

except Exception as e:
    print(f"\nNote: Could not perform alignment.")
    print(f"Error: {e}")
    print("\nClustalW may not be installed on your system.")
    print("To install ClustalW:")
    print("  - Ubuntu/Debian: sudo apt-get install clustalw")
    print("  - macOS: brew install clustalw")
    print("  - Or download from: http://www.clustal.org/")
    print("\nYou can still view the downloaded sequences in:")
    print(f"  {output_fasta}")

# ============================================================================
# DONE!
# ============================================================================
print("\n" + "=" * 70)
print("Analysis Complete!")
print("=" * 70)
print("\nFiles created:")
print(f"  1. Sequences: {output_fasta}")
print(f"  2. Alignment: ../results/dengue_ns1_alignment.aln (if ClustalW available)")
print("\nYou can now examine these files to learn more about Dengue virus NS1 proteins!")
