#!/usr/bin/env python3
"""
Download Complete Dengue Dataset
Downloads one full-length polyprotein sequence from each serotype (DENV-1, 2, 3, 4)
"""

from Bio import Entrez, SeqIO
import os

# Configure Entrez
Entrez.email = "your.email@example.com"

print("=" * 70)
print("Downloading Complete Dengue Dataset")
print("=" * 70)

# Full-length polyprotein accessions for each serotype
# These are verified complete polyproteins
accession_numbers = {
    "DENV-1": "NP_059433.1",      # Dengue virus type 1, complete polyprotein
    "DENV-2": "NP_056776.2",      # Dengue virus type 2, complete polyprotein
    "DENV-3": "YP_001621843.1",   # Dengue virus type 3, complete polyprotein
    "DENV-4": "NP_073286.1",      # Dengue virus type 4, complete polyprotein
}

print("\nTarget sequences:")
for serotype, accession in accession_numbers.items():
    print(f"  {serotype}: {accession}")

print("\n" + "=" * 70)
print("Downloading sequences from NCBI...")
print("=" * 70)

sequences = []
failed = []

for serotype, accession in accession_numbers.items():
    try:
        print(f"\n{serotype} ({accession}):")
        print(f"  Fetching from NCBI...")

        handle = Entrez.efetch(
            db="protein",
            id=accession,
            rettype="fasta",
            retmode="text"
        )

        record = SeqIO.read(handle, "fasta")
        handle.close()

        length = len(record.seq)
        starts_with_M = str(record.seq)[0] == 'M'

        print(f"  ✓ Downloaded: {record.description[:60]}...")
        print(f"  Length: {length} amino acids")
        print(f"  Starts with M: {'✓ Yes' if starts_with_M else '✗ No'}")

        # Check if full-length
        if 3380 <= length <= 3400 and starts_with_M:
            print(f"  Status: ✓ FULL-LENGTH polyprotein")
            sequences.append(record)
        else:
            print(f"  Status: ✗ WARNING - May not be complete")
            print(f"    Expected: 3380-3400 aa, starts with M")
            failed.append(serotype)

    except Exception as e:
        print(f"  ✗ Error: {e}")
        failed.append(serotype)

print("\n" + "=" * 70)
print("Summary")
print("=" * 70)
print(f"\nSuccessfully downloaded: {len(sequences)}/4 sequences")

if failed:
    print(f"\nFailed or incomplete: {', '.join(failed)}")
else:
    print("\n✓ All 4 serotypes successfully downloaded!")

# Save sequences
if sequences:
    output_file = "../data/dengue_complete_polyproteins.fasta"

    print(f"\nSaving to: {output_file}")
    with open(output_file, "w") as output_handle:
        SeqIO.write(sequences, output_handle, "fasta")

    print("\n" + "=" * 70)
    print("Final Dataset")
    print("=" * 70)

    for i, seq in enumerate(sequences, 1):
        print(f"\n{i}. {seq.id}")
        print(f"   Length: {len(seq.seq)} aa")
        print(f"   First 30 aa: {str(seq.seq)[:30]}")
        print(f"   Last 30 aa:  {str(seq.seq)[-30:]}")

    print("\n" + "=" * 70)
    print("✓ Complete dataset ready for alignment!")
    print("=" * 70)
    print(f"\nNext step: Run alignment with the new dataset")
    print(f"File: {output_file}")
else:
    print("\n✗ No sequences were successfully downloaded")

print()
