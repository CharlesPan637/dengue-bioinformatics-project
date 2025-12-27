#!/usr/bin/env python3
"""
Alignment Visualization Script
This script creates a colorful visualization of the protein sequence alignment
Colors represent different amino acid properties for easy interpretation
"""

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from Bio import AlignIO
import numpy as np

# ============================================================================
# STEP 1: Define color scheme for amino acids based on their properties
# ============================================================================
# Each amino acid is colored by its biochemical properties
# This helps identify conserved functional regions

amino_acid_colors = {
    # Hydrophobic (non-polar) - Orange/Yellow tones
    'A': '#FFA500',  # Alanine
    'V': '#FF8C00',  # Valine
    'I': '#FF7F00',  # Isoleucine
    'L': '#FF6347',  # Leucine
    'M': '#FFD700',  # Methionine
    'F': '#DAA520',  # Phenylalanine
    'W': '#B8860B',  # Tryptophan
    'P': '#FFE4B5',  # Proline

    # Polar (uncharged) - Green tones
    'S': '#90EE90',  # Serine
    'T': '#3CB371',  # Threonine
    'C': '#2E8B57',  # Cysteine
    'Y': '#228B22',  # Tyrosine
    'N': '#00FA9A',  # Asparagine
    'Q': '#00FF7F',  # Glutamine

    # Positively charged (basic) - Blue tones
    'K': '#4169E1',  # Lysine
    'R': '#0000FF',  # Arginine
    'H': '#1E90FF',  # Histidine

    # Negatively charged (acidic) - Red tones
    'D': '#FF0000',  # Aspartic acid
    'E': '#DC143C',  # Glutamic acid

    # Special
    'G': '#D3D3D3',  # Glycine (gray - most flexible)
    '-': '#FFFFFF',  # Gap (white)
    'X': '#808080',  # Unknown (dark gray)
}

# ============================================================================
# STEP 2: Read the alignment file
# ============================================================================
print("=" * 70)
print("Dengue Virus Sequence Alignment Visualization")
print("=" * 70)

alignment_file = "../results/dengue_complete_alignment.aln"
print(f"\nReading alignment from: {alignment_file}")

# Read the ClustalW alignment
alignment = AlignIO.read(alignment_file, "clustal")

print(f"Number of sequences: {len(alignment)}")
print(f"Alignment length: {alignment.get_alignment_length()}")

# ============================================================================
# STEP 3: Prepare data for visualization
# ============================================================================
print("\nPreparing visualization...")

# Extract sequence IDs (shortened for display)
seq_ids = [record.id.split('.')[0] for record in alignment]

# Get the alignment as a numpy array for easier processing
alignment_array = np.array([list(rec.seq) for rec in alignment])

# Calculate conservation score for each position
# (What percentage of sequences have the same amino acid at each position)
def calculate_conservation(column):
    """Calculate conservation score (0-1) for an alignment column"""
    # Remove gaps
    column_no_gaps = [aa for aa in column if aa != '-']
    if len(column_no_gaps) == 0:
        return 0
    # Find most common amino acid
    unique, counts = np.unique(column_no_gaps, return_counts=True)
    max_count = counts.max()
    return max_count / len(column_no_gaps)

conservation_scores = []
for i in range(alignment_array.shape[1]):
    score = calculate_conservation(alignment_array[:, i])
    conservation_scores.append(score)

# ============================================================================
# STEP 4: Create visualization
# ============================================================================
print("Creating visualization...")

# We'll visualize a portion of the alignment (first 100 positions)
# You can change this to view different regions
start_pos = 0
end_pos = min(100, len(conservation_scores))
window_size = end_pos - start_pos

# Create figure with two subplots
# Top: Conservation score
# Bottom: Colored alignment
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(20, 8),
                                gridspec_kw={'height_ratios': [1, 4]})

# ============================================================================
# TOP PANEL: Conservation score plot
# ============================================================================
positions = range(start_pos, end_pos)
ax1.fill_between(positions, conservation_scores[start_pos:end_pos],
                  alpha=0.7, color='steelblue')
ax1.plot(positions, conservation_scores[start_pos:end_pos],
         color='darkblue', linewidth=2)
ax1.set_xlim(start_pos, end_pos)
ax1.set_ylim(0, 1)
ax1.set_ylabel('Conservation\nScore', fontsize=10, fontweight='bold')
ax1.set_title('Sequence Alignment Visualization (Colored by Amino Acid Properties)',
              fontsize=14, fontweight='bold', pad=20)
ax1.grid(True, alpha=0.3)
ax1.axhline(y=0.5, color='red', linestyle='--', alpha=0.5, linewidth=1)
ax1.text(end_pos - 5, 0.52, 'High conservation', fontsize=8, color='red')

# ============================================================================
# BOTTOM PANEL: Colored alignment
# ============================================================================
# Set up the plot
ax2.set_xlim(start_pos - 0.5, end_pos - 0.5)
ax2.set_ylim(-0.5, len(seq_ids) - 0.5)

# Draw each amino acid as a colored rectangle
box_width = 1.0
box_height = 0.9

for seq_idx, (seq_id, sequence) in enumerate(zip(seq_ids, alignment_array)):
    for pos in range(start_pos, end_pos):
        aa = sequence[pos]
        color = amino_acid_colors.get(aa.upper(), '#808080')

        # Create rectangle for this amino acid
        rect = patches.Rectangle((pos - 0.5, seq_idx - 0.45),
                                  box_width, box_height,
                                  facecolor=color,
                                  edgecolor='none')
        ax2.add_patch(rect)

        # Add amino acid letter if box is wide enough
        if window_size <= 50:  # Only show letters for smaller windows
            ax2.text(pos, seq_idx, aa,
                    ha='center', va='center',
                    fontsize=8, fontweight='bold',
                    color='white' if aa != '-' else 'black')

# Set labels and formatting
ax2.set_yticks(range(len(seq_ids)))
ax2.set_yticklabels(seq_ids, fontsize=10)
ax2.set_xlabel('Position in Alignment', fontsize=12, fontweight='bold')
ax2.set_ylabel('Sequence ID', fontsize=12, fontweight='bold')

# Add grid lines for easier reading
for i in range(len(seq_ids) + 1):
    ax2.axhline(y=i - 0.5, color='gray', linewidth=0.5, alpha=0.3)

# ============================================================================
# STEP 5: Add legend explaining the color scheme
# ============================================================================
# Create legend patches
legend_elements = [
    patches.Patch(facecolor='#FFA500', label='Hydrophobic (A,V,I,L,M,F,W,P)'),
    patches.Patch(facecolor='#90EE90', label='Polar (S,T,C,Y,N,Q)'),
    patches.Patch(facecolor='#4169E1', label='Positive charge (K,R,H)'),
    patches.Patch(facecolor='#FF0000', label='Negative charge (D,E)'),
    patches.Patch(facecolor='#D3D3D3', label='Glycine (G)'),
    patches.Patch(facecolor='#FFFFFF', edgecolor='black', label='Gap (-)'),
]

ax2.legend(handles=legend_elements, loc='lower center',
          bbox_to_anchor=(0.5, -0.15), ncol=3,
          fontsize=9, title='Amino Acid Properties',
          title_fontsize=10, framealpha=0.9)

# ============================================================================
# STEP 6: Save the figure
# ============================================================================
plt.tight_layout()
output_file = '../results/alignment_visualization.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"\nVisualization saved to: {output_file}")

# Also create a full-length overview (compressed view)
print("\nCreating full-length overview...")

# ============================================================================
# STEP 7: Create a full-length compressed view
# ============================================================================
fig2, ax3 = plt.subplots(1, 1, figsize=(20, 6))

# Show entire alignment, compressed
full_length = len(conservation_scores)
box_width_full = max(0.5, 20.0 / full_length * 10)  # Adjust box width for full view

ax3.set_xlim(-0.5, full_length - 0.5)
ax3.set_ylim(-0.5, len(seq_ids) - 0.5)

# Draw compressed alignment
for seq_idx, (seq_id, sequence) in enumerate(zip(seq_ids, alignment_array)):
    for pos in range(full_length):
        aa = sequence[pos]
        color = amino_acid_colors.get(aa.upper(), '#808080')

        rect = patches.Rectangle((pos - 0.5, seq_idx - 0.45),
                                  box_width_full, 0.9,
                                  facecolor=color,
                                  edgecolor='none')
        ax3.add_patch(rect)

# Set labels
ax3.set_yticks(range(len(seq_ids)))
ax3.set_yticklabels(seq_ids, fontsize=10)
ax3.set_xlabel('Position in Alignment', fontsize=12, fontweight='bold')
ax3.set_ylabel('Sequence ID', fontsize=12, fontweight='bold')
ax3.set_title('Full-Length Alignment Overview', fontsize=14, fontweight='bold', pad=20)

# Add legend
ax3.legend(handles=legend_elements, loc='lower center',
          bbox_to_anchor=(0.5, -0.12), ncol=3,
          fontsize=9, title='Amino Acid Properties',
          title_fontsize=10, framealpha=0.9)

# Save full-length view
output_file_full = '../results/alignment_full_view.png'
plt.tight_layout()
plt.savefig(output_file_full, dpi=300, bbox_inches='tight')
print(f"Full-length view saved to: {output_file_full}")

# ============================================================================
# STEP 8: Display some statistics
# ============================================================================
print("\n" + "=" * 70)
print("Alignment Statistics")
print("=" * 70)

# Calculate overall conservation
avg_conservation = np.mean(conservation_scores)
print(f"\nAverage conservation score: {avg_conservation:.2%}")

# Find highly conserved positions (>80% conservation)
highly_conserved = [i for i, score in enumerate(conservation_scores) if score > 0.8]
print(f"Number of highly conserved positions (>80%): {len(highly_conserved)}")

# Find completely conserved positions (100% conservation)
fully_conserved = [i for i, score in enumerate(conservation_scores) if score == 1.0]
print(f"Number of fully conserved positions (100%): {len(fully_conserved)}")

# Count gaps
total_gaps = np.sum(alignment_array == '-')
total_positions = alignment_array.size
gap_percentage = (total_gaps / total_positions) * 100
print(f"\nGap percentage in alignment: {gap_percentage:.2f}%")

print("\n" + "=" * 70)
print("Visualization Complete!")
print("=" * 70)
print("\nGenerated files:")
print(f"  1. {output_file} - Detailed view (first 100 positions)")
print(f"  2. {output_file_full} - Full-length overview")
print("\nColor coding:")
print("  - Orange/Yellow: Hydrophobic amino acids")
print("  - Green: Polar amino acids")
print("  - Blue: Positively charged amino acids")
print("  - Red: Negatively charged amino acids")
print("  - Gray: Glycine (flexible)")
print("  - White: Gaps in alignment")
print("\nHigher conservation scores indicate positions where")
print("amino acids are the same across all sequences.")
print("=" * 70)
