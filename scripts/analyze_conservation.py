#!/usr/bin/env python3
"""
Conserved Region Analysis Script
This script identifies and analyzes the most conserved regions in the alignment
Helps understand which parts of the viral proteins are functionally critical
"""

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from Bio import AlignIO
import numpy as np
from collections import Counter

# ============================================================================
# STEP 1: Read the alignment
# ============================================================================
print("=" * 70)
print("Conserved Region Analysis - Dengue Virus Proteins")
print("=" * 70)

alignment_file = "../results/dengue_complete_alignment.aln"
print(f"\nReading alignment from: {alignment_file}")

alignment = AlignIO.read(alignment_file, "clustal")
print(f"Number of sequences: {len(alignment)}")
print(f"Alignment length: {alignment.get_alignment_length()}")

# Convert alignment to array
alignment_array = np.array([list(rec.seq) for rec in alignment])
seq_ids = [record.id for record in alignment]

# ============================================================================
# STEP 2: Calculate detailed conservation metrics
# ============================================================================
print("\n" + "=" * 70)
print("Calculating Conservation Metrics")
print("=" * 70)

def calculate_conservation_detailed(column):
    """
    Calculate conservation score and return details
    Returns: (score, most_common_aa, count, total_non_gap)
    """
    # Remove gaps for conservation calculation
    column_no_gaps = [aa for aa in column if aa != '-']

    if len(column_no_gaps) == 0:
        return 0, '-', 0, 0

    # Count amino acids
    aa_counts = Counter(column_no_gaps)
    most_common_aa, count = aa_counts.most_common(1)[0]

    score = count / len(column_no_gaps)
    return score, most_common_aa, count, len(column_no_gaps)

# Calculate conservation for each position
conservation_data = []
for i in range(alignment_array.shape[1]):
    score, aa, count, total = calculate_conservation_detailed(alignment_array[:, i])
    conservation_data.append({
        'position': i,
        'score': score,
        'amino_acid': aa,
        'count': count,
        'total': total
    })

conservation_scores = [d['score'] for d in conservation_data]

# ============================================================================
# STEP 3: Identify conserved regions (using sliding window)
# ============================================================================
print("\nIdentifying conserved regions...")

def find_conserved_regions(scores, window_size=20, threshold=0.8):
    """
    Find regions with high average conservation using sliding window
    Returns list of (start, end, avg_score) tuples
    """
    regions = []
    in_region = False
    region_start = 0

    for i in range(len(scores) - window_size + 1):
        window_scores = scores[i:i+window_size]
        avg_score = np.mean(window_scores)

        if avg_score >= threshold and not in_region:
            # Start of a conserved region
            region_start = i
            in_region = True
        elif avg_score < threshold and in_region:
            # End of a conserved region
            regions.append((region_start, i, np.mean(scores[region_start:i])))
            in_region = False

    # Close any open region
    if in_region:
        regions.append((region_start, len(scores), np.mean(scores[region_start:])))

    return regions

# Find conserved regions
conserved_regions = find_conserved_regions(conservation_scores, window_size=20, threshold=0.9)

print(f"\nFound {len(conserved_regions)} highly conserved regions (>90% conservation)")

# ============================================================================
# STEP 4: Analyze the top conserved regions
# ============================================================================
print("\n" + "=" * 70)
print("Top 10 Most Conserved Regions")
print("=" * 70)

# Sort by length and conservation score
scored_regions = []
for start, end, avg_score in conserved_regions:
    length = end - start
    scored_regions.append((start, end, avg_score, length))

# Sort by average score, then by length
scored_regions.sort(key=lambda x: (x[2], x[3]), reverse=True)

# Analyze top 10 regions
top_regions = scored_regions[:10]

for idx, (start, end, avg_score, length) in enumerate(top_regions, 1):
    print(f"\n{'='*70}")
    print(f"Region {idx}: Positions {start}-{end} (Length: {length} aa)")
    print(f"Average Conservation: {avg_score:.2%}")
    print(f"{'='*70}")

    # Extract the consensus sequence
    consensus = []
    for pos in range(start, end):
        aa = conservation_data[pos]['amino_acid']
        consensus.append(aa)

    consensus_seq = ''.join(consensus)

    # Display sequence in chunks of 60
    print("\nConsensus Sequence:")
    for i in range(0, len(consensus_seq), 60):
        chunk = consensus_seq[i:i+60]
        print(f"  {start+i:4d}: {chunk}")

    # Analyze amino acid composition
    aa_composition = Counter(consensus_seq)

    print("\nAmino Acid Composition:")
    # Group by property
    hydrophobic = ['A', 'V', 'I', 'L', 'M', 'F', 'W', 'P']
    polar = ['S', 'T', 'C', 'Y', 'N', 'Q']
    positive = ['K', 'R', 'H']
    negative = ['D', 'E']

    hydrophobic_count = sum(aa_composition.get(aa, 0) for aa in hydrophobic)
    polar_count = sum(aa_composition.get(aa, 0) for aa in polar)
    positive_count = sum(aa_composition.get(aa, 0) for aa in positive)
    negative_count = sum(aa_composition.get(aa, 0) for aa in negative)
    glycine_count = aa_composition.get('G', 0)

    total = len(consensus_seq)
    print(f"  Hydrophobic: {hydrophobic_count}/{total} ({hydrophobic_count/total*100:.1f}%)")
    print(f"  Polar:       {polar_count}/{total} ({polar_count/total*100:.1f}%)")
    print(f"  Positive:    {positive_count}/{total} ({positive_count/total*100:.1f}%)")
    print(f"  Negative:    {negative_count}/{total} ({negative_count/total*100:.1f}%)")
    print(f"  Glycine:     {glycine_count}/{total} ({glycine_count/total*100:.1f}%)")

    # Identify perfectly conserved positions in this region
    perfect_positions = []
    for pos in range(start, end):
        if conservation_data[pos]['score'] == 1.0:
            perfect_positions.append(pos)

    print(f"\nPerfectly conserved positions: {len(perfect_positions)}/{length} ({len(perfect_positions)/length*100:.1f}%)")

    # Show actual alignment for this region
    print(f"\nAlignment view:")
    for seq_idx, seq_id in enumerate(seq_ids):
        region_seq = ''.join(alignment_array[seq_idx, start:end])
        print(f"  {seq_id:15s}: {region_seq[:60]}")

# ============================================================================
# STEP 5: Find fully conserved motifs
# ============================================================================
print("\n" + "=" * 70)
print("Perfectly Conserved Motifs (100% identical)")
print("=" * 70)

def find_perfect_motifs(scores, data, min_length=5):
    """Find stretches of perfectly conserved positions"""
    motifs = []
    in_motif = False
    motif_start = 0

    for i, score in enumerate(scores):
        if score == 1.0 and not in_motif:
            motif_start = i
            in_motif = True
        elif score < 1.0 and in_motif:
            if i - motif_start >= min_length:
                motifs.append((motif_start, i))
            in_motif = False

    # Close any open motif
    if in_motif and len(scores) - motif_start >= min_length:
        motifs.append((motif_start, len(scores)))

    return motifs

perfect_motifs = find_perfect_motifs(conservation_scores, conservation_data, min_length=5)

print(f"\nFound {len(perfect_motifs)} perfectly conserved motifs (≥5 amino acids)")

# Show top 15 longest motifs
perfect_motifs_sorted = sorted(perfect_motifs, key=lambda x: x[1]-x[0], reverse=True)

for idx, (start, end) in enumerate(perfect_motifs_sorted[:15], 1):
    length = end - start
    motif_seq = ''.join([conservation_data[i]['amino_acid'] for i in range(start, end)])
    print(f"\n{idx:2d}. Position {start:4d}-{end:4d} (Length: {length:2d}): {motif_seq}")

# ============================================================================
# STEP 6: Create visualization of conserved regions
# ============================================================================
print("\n" + "=" * 70)
print("Creating Conservation Map Visualization")
print("=" * 70)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(20, 8),
                                gridspec_kw={'height_ratios': [2, 1]})

# Top panel: Conservation score with highlighted regions
positions = range(len(conservation_scores))
ax1.fill_between(positions, conservation_scores, alpha=0.6, color='lightblue')
ax1.plot(positions, conservation_scores, color='darkblue', linewidth=1, alpha=0.8)

# Highlight top conserved regions
colors = plt.cm.rainbow(np.linspace(0, 1, len(top_regions)))
for idx, ((start, end, avg_score, length), color) in enumerate(zip(top_regions, colors)):
    ax1.axvspan(start, end, alpha=0.3, color=color, label=f'Region {idx+1}')
    ax1.text(start + length/2, avg_score + 0.02, f'R{idx+1}',
             ha='center', fontsize=8, fontweight='bold')

ax1.axhline(y=0.9, color='red', linestyle='--', alpha=0.5, linewidth=1)
ax1.axhline(y=1.0, color='darkred', linestyle='-', alpha=0.7, linewidth=1.5)

ax1.set_xlim(0, len(conservation_scores))
ax1.set_ylim(0, 1.05)
ax1.set_ylabel('Conservation Score', fontsize=12, fontweight='bold')
ax1.set_title('Conservation Map with Highlighted Conserved Regions',
              fontsize=14, fontweight='bold', pad=20)
ax1.grid(True, alpha=0.3)
ax1.legend(loc='lower center', bbox_to_anchor=(0.5, -0.25), fontsize=8, ncol=5, framealpha=0.9)

# Bottom panel: Region map
ax2.set_xlim(0, len(conservation_scores))
ax2.set_ylim(0, 5)

# Draw regions as bars
for idx, ((start, end, avg_score, length), color) in enumerate(zip(top_regions, colors)):
    height = avg_score * 3  # Scale for visibility
    rect = patches.Rectangle((start, 1), length, height,
                              facecolor=color, edgecolor='black', linewidth=1)
    ax2.add_patch(rect)
    ax2.text(start + length/2, 1 + height + 0.2, f'R{idx+1}\n{length}aa',
             ha='center', va='bottom', fontsize=8, fontweight='bold')

ax2.set_xlabel('Position in Alignment', fontsize=12, fontweight='bold')
ax2.set_ylabel('Conservation\nLevel', fontsize=10, fontweight='bold')
ax2.set_yticks([])
ax2.set_title('Conserved Region Overview', fontsize=12, fontweight='bold')

plt.tight_layout()
output_file = '../results/conservation_map.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"\nConservation map saved to: {output_file}")

# ============================================================================
# STEP 7: Create a detailed heatmap of top region
# ============================================================================
print("\nCreating detailed heatmap of most conserved region...")

if len(top_regions) > 0:
    # Get the most conserved region
    start, end, avg_score, length = top_regions[0]

    fig, ax = plt.subplots(figsize=(20, 6))

    # Create matrix for heatmap
    region_matrix = alignment_array[:, start:end]

    # Convert to numeric for heatmap (each unique AA gets a number)
    unique_aas = list(set(region_matrix.flatten()))
    aa_to_num = {aa: idx for idx, aa in enumerate(unique_aas)}
    numeric_matrix = np.array([[aa_to_num[aa] for aa in row] for row in region_matrix])

    # Create heatmap
    im = ax.imshow(numeric_matrix, aspect='auto', cmap='tab20', interpolation='nearest')

    # Add amino acid letters
    for i in range(len(seq_ids)):
        for j in range(min(length, 100)):  # Limit to first 100 positions
            if j < length:
                aa = region_matrix[i, j]
                ax.text(j, i, aa, ha='center', va='center',
                       fontsize=8, fontweight='bold', color='white')

    ax.set_yticks(range(len(seq_ids)))
    ax.set_yticklabels([sid.split('.')[0] for sid in seq_ids])
    ax.set_xlabel(f'Position (relative to start at {start})', fontsize=12, fontweight='bold')
    ax.set_ylabel('Sequence ID', fontsize=12, fontweight='bold')
    ax.set_title(f'Most Conserved Region Detail: Positions {start}-{end}\n'
                 f'Average Conservation: {avg_score:.2%}',
                 fontsize=14, fontweight='bold', pad=20)

    # Limit x-axis to first 100 positions for readability
    ax.set_xlim(-0.5, min(length, 100) - 0.5)

    plt.tight_layout()
    output_file2 = '../results/conserved_region_detail.png'
    plt.savefig(output_file2, dpi=300, bbox_inches='tight')
    print(f"Detailed region view saved to: {output_file2}")

# ============================================================================
# STEP 8: Generate summary statistics
# ============================================================================
print("\n" + "=" * 70)
print("Conservation Summary Statistics")
print("=" * 70)

avg_conservation = np.mean(conservation_scores)
median_conservation = np.median(conservation_scores)
std_conservation = np.std(conservation_scores)

print(f"\nOverall Statistics:")
print(f"  Average conservation:    {avg_conservation:.2%}")
print(f"  Median conservation:     {median_conservation:.2%}")
print(f"  Std deviation:           {std_conservation:.2%}")

# Conservation distribution
perfect = sum(1 for s in conservation_scores if s == 1.0)
high = sum(1 for s in conservation_scores if 0.8 <= s < 1.0)
medium = sum(1 for s in conservation_scores if 0.5 <= s < 0.8)
low = sum(1 for s in conservation_scores if s < 0.5)

total_pos = len(conservation_scores)
print(f"\nConservation Distribution:")
print(f"  Perfect (100%):      {perfect:5d} positions ({perfect/total_pos*100:5.1f}%)")
print(f"  High (80-99%):       {high:5d} positions ({high/total_pos*100:5.1f}%)")
print(f"  Medium (50-79%):     {medium:5d} positions ({medium/total_pos*100:5.1f}%)")
print(f"  Low (<50%):          {low:5d} positions ({low/total_pos*100:5.1f}%)")

print("\n" + "=" * 70)
print("Analysis Complete!")
print("=" * 70)
print("\nGenerated files:")
print(f"  1. {output_file}")
print(f"  2. {output_file2}")
print("\nInterpretation:")
print("  - Perfectly conserved regions (100%) are critical for viral function")
print("  - These regions likely include:")
print("    * Active sites of enzymes")
print("    * Structural elements essential for protein folding")
print("    * Binding sites for host cell receptors")
print("    * RNA binding domains")
print("  - Mutations in these regions would likely be lethal to the virus")
print("=" * 70)
