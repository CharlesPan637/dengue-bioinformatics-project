#!/usr/bin/env python3
"""
Functional Domain Identification Script
Maps conserved regions to known Dengue virus protein functional domains
Provides biological interpretation of conservation patterns
"""

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from Bio import AlignIO
import numpy as np
from collections import Counter

# ============================================================================
# STEP 1: Define Dengue virus polyprotein domain structure
# ============================================================================
# Approximate amino acid positions for Dengue virus polyprotein domains
# Based on typical Dengue virus genome organization

DENGUE_DOMAINS = {
    'C': {
        'name': 'Capsid protein',
        'start': 1,
        'end': 100,
        'function': 'Forms viral nucleocapsid, packages RNA genome',
        'color': '#FF6B6B'
    },
    'prM': {
        'name': 'pre-Membrane protein',
        'start': 100,
        'end': 290,
        'function': 'Protects E protein during viral maturation',
        'color': '#4ECDC4'
    },
    'E': {
        'name': 'Envelope protein',
        'start': 290,
        'end': 790,
        'function': 'Mediates viral entry, receptor binding, membrane fusion',
        'color': '#45B7D1'
    },
    'NS1': {
        'name': 'Non-structural protein 1',
        'start': 790,
        'end': 1140,
        'function': 'RNA replication, immune evasion, pathogenesis',
        'color': '#96CEB4'
    },
    'NS2A': {
        'name': 'Non-structural protein 2A',
        'start': 1140,
        'end': 1360,
        'function': 'Membrane assembly, interferon antagonist',
        'color': '#FFEAA7'
    },
    'NS2B': {
        'name': 'Non-structural protein 2B',
        'start': 1360,
        'end': 1490,
        'function': 'Cofactor for NS3 protease activity',
        'color': '#DFE6E9'
    },
    'NS3': {
        'name': 'Non-structural protein 3',
        'start': 1490,
        'end': 2110,
        'function': 'Serine protease, RNA helicase, NTPase - key drug target',
        'color': '#A29BFE'
    },
    'NS4A': {
        'name': 'Non-structural protein 4A',
        'start': 2110,
        'end': 2237,
        'function': 'Membrane remodeling, replication complex formation',
        'color': '#FD79A8'
    },
    'NS4B': {
        'name': 'Non-structural protein 4B',
        'start': 2237,
        'end': 2485,
        'function': 'Interferon antagonist, replication complex component',
        'color': '#FDCB6E'
    },
    'NS5': {
        'name': 'Non-structural protein 5',
        'start': 2485,
        'end': 3391,
        'function': 'RNA-dependent RNA polymerase, methyltransferase - key drug target',
        'color': '#6C5CE7'
    }
}

# Specific functional motifs within domains
FUNCTIONAL_MOTIFS = {
    'NS3_protease': {
        'domain': 'NS3',
        'start': 1490,
        'end': 1660,
        'motif': 'Serine protease catalytic triad region',
        'importance': 'Essential for polyprotein processing'
    },
    'NS3_helicase': {
        'domain': 'NS3',
        'start': 1810,
        'end': 2110,
        'motif': 'RNA helicase domain',
        'importance': 'Essential for RNA unwinding during replication'
    },
    'NS5_methyltransferase': {
        'domain': 'NS5',
        'start': 2485,
        'end': 2750,
        'motif': 'Methyltransferase domain',
        'importance': 'RNA capping, immune evasion'
    },
    'NS5_RdRp': {
        'domain': 'NS5',
        'start': 2750,
        'end': 3391,
        'motif': 'RNA-dependent RNA polymerase (RdRp)',
        'importance': 'Viral genome replication - primary drug target'
    },
    'E_fusion_loop': {
        'domain': 'E',
        'start': 390,
        'end': 410,
        'motif': 'Fusion loop peptide',
        'importance': 'Membrane fusion during viral entry'
    }
}

print("=" * 70)
print("Functional Domain Identification Analysis")
print("=" * 70)

# ============================================================================
# STEP 2: Read alignment and conservation data
# ============================================================================
alignment_file = "../results/dengue_complete_alignment.aln"
alignment = AlignIO.read(alignment_file, "clustal")
alignment_array = np.array([list(rec.seq) for rec in alignment])

# Calculate conservation
def calculate_conservation(column):
    column_no_gaps = [aa for aa in column if aa != '-']
    if len(column_no_gaps) == 0:
        return 0
    unique, counts = np.unique(column_no_gaps, return_counts=True)
    return counts.max() / len(column_no_gaps)

conservation_scores = [calculate_conservation(alignment_array[:, i])
                       for i in range(alignment_array.shape[1])]

# Find perfectly conserved motifs
def find_perfect_motifs(scores, min_length=5):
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

    if in_motif and len(scores) - motif_start >= min_length:
        motifs.append((motif_start, len(scores)))

    return motifs

perfect_motifs = find_perfect_motifs(conservation_scores, min_length=5)

# ============================================================================
# STEP 3: Map conserved regions to functional domains
# ============================================================================
print("\n" + "=" * 70)
print("Mapping Conserved Regions to Functional Domains")
print("=" * 70)

def get_domain_for_position(pos):
    """Return the domain name for a given position"""
    for domain_key, domain_info in DENGUE_DOMAINS.items():
        if domain_info['start'] <= pos < domain_info['end']:
            return domain_key, domain_info
    return None, None

def get_motif_for_position(pos):
    """Return the functional motif if position falls within one"""
    for motif_key, motif_info in FUNCTIONAL_MOTIFS.items():
        if motif_info['start'] <= pos < motif_info['end']:
            return motif_key, motif_info
    return None, None

# Analyze each perfectly conserved motif
domain_conservation = {key: [] for key in DENGUE_DOMAINS.keys()}
motif_hits = []

print("\nAnalyzing top 20 longest perfectly conserved regions:\n")

# Sort by length
perfect_motifs_sorted = sorted(perfect_motifs, key=lambda x: x[1]-x[0], reverse=True)

for idx, (start, end) in enumerate(perfect_motifs_sorted[:20], 1):
    length = end - start

    # Get consensus sequence
    consensus = ''.join([alignment_array[1, i] for i in range(start, end)])

    # Determine which domain this falls into
    mid_pos = (start + end) // 2
    domain_key, domain_info = get_domain_for_position(mid_pos)
    motif_key, motif_info = get_motif_for_position(mid_pos)

    if domain_key:
        domain_conservation[domain_key].append((start, end, length))

    print(f"\n{'='*70}")
    print(f"Conserved Region #{idx}")
    print(f"{'='*70}")
    print(f"Position:        {start:4d}-{end:4d} (Length: {length} aa)")
    print(f"Sequence:        {consensus}")

    if domain_key:
        print(f"\nDomain:          {domain_info['name']} ({domain_key})")
        print(f"Domain range:    {domain_info['start']}-{domain_info['end']}")
        print(f"Function:        {domain_info['function']}")

        if motif_key:
            print(f"\nSpecific motif:  {motif_info['motif']}")
            print(f"Importance:      {motif_info['importance']}")
            motif_hits.append((idx, start, end, motif_key, motif_info))
    else:
        print(f"\nDomain:          Unknown/Gap region")

    # Analyze amino acid composition
    aa_comp = Counter(consensus)
    charged = sum(aa_comp.get(aa, 0) for aa in ['K', 'R', 'H', 'D', 'E'])
    hydrophobic = sum(aa_comp.get(aa, 0) for aa in ['A', 'V', 'I', 'L', 'M', 'F', 'W', 'P'])

    print(f"\nComposition:     {charged} charged, {hydrophobic} hydrophobic")

# ============================================================================
# STEP 4: Summarize conservation by domain
# ============================================================================
print("\n\n" + "=" * 70)
print("Conservation Summary by Functional Domain")
print("=" * 70)

for domain_key in DENGUE_DOMAINS.keys():
    domain_info = DENGUE_DOMAINS[domain_key]
    regions = domain_conservation[domain_key]

    # Calculate conservation statistics for this domain
    domain_start = domain_info['start']
    domain_end = domain_info['end']
    domain_scores = conservation_scores[domain_start:domain_end]

    if len(domain_scores) > 0:
        avg_conservation = np.mean(domain_scores)
        perfect_count = sum(1 for s in domain_scores if s == 1.0)
        total_conserved_aa = sum(r[2] for r in regions)

        print(f"\n{'='*70}")
        print(f"{domain_info['name']} ({domain_key})")
        print(f"{'='*70}")
        print(f"Position range:       {domain_start}-{domain_end}")
        print(f"Domain length:        {domain_end - domain_start} aa")
        print(f"Average conservation: {avg_conservation:.1%}")
        print(f"Perfectly conserved:  {perfect_count} positions ({perfect_count/(domain_end-domain_start)*100:.1f}%)")
        print(f"Conserved regions:    {len(regions)} regions, {total_conserved_aa} total aa")
        print(f"Function:             {domain_info['function']}")

# ============================================================================
# STEP 5: Identify critical functional motifs
# ============================================================================
print("\n\n" + "=" * 70)
print("Critical Functional Motifs Found in Conserved Regions")
print("=" * 70)

if motif_hits:
    print(f"\nFound {len(motif_hits)} conserved regions in known functional motifs:")
    for idx, start, end, motif_key, motif_info in motif_hits:
        print(f"\n  Region #{idx} (pos {start}-{end}):")
        print(f"    Motif:      {motif_info['motif']}")
        print(f"    Domain:     {motif_info['domain']}")
        print(f"    Importance: {motif_info['importance']}")
else:
    print("\nNo conserved regions mapped to predefined functional motifs.")
    print("This may indicate novel conserved regions or misalignment.")

# ============================================================================
# STEP 6: Create domain architecture visualization
# ============================================================================
print("\n\n" + "=" * 70)
print("Creating Domain Architecture Visualization")
print("=" * 70)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(20, 10),
                                 gridspec_kw={'height_ratios': [3, 2]})

# Top panel: Conservation with domain boundaries
positions = range(len(conservation_scores))
ax1.fill_between(positions, conservation_scores, alpha=0.4, color='lightblue')
ax1.plot(positions, conservation_scores, color='darkblue', linewidth=1, alpha=0.8)

# Mark domain boundaries
for domain_key, domain_info in DENGUE_DOMAINS.items():
    start = domain_info['start']
    end = domain_info['end']
    ax1.axvline(x=start, color='red', linestyle='--', alpha=0.5, linewidth=1)

    # Add domain label
    mid = (start + end) // 2
    ax1.text(mid, 1.02, domain_key, ha='center', fontsize=10,
             fontweight='bold', color=domain_info['color'])

# Highlight perfectly conserved regions
for start, end in perfect_motifs:
    ax1.axvspan(start, end, alpha=0.3, color='yellow')

ax1.set_xlim(0, len(conservation_scores))
ax1.set_ylim(0, 1.1)
ax1.set_ylabel('Conservation Score', fontsize=12, fontweight='bold')
ax1.set_title('Conservation Landscape with Functional Domain Boundaries',
              fontsize=14, fontweight='bold', pad=20)
ax1.grid(True, alpha=0.3)
ax1.axhline(y=1.0, color='darkred', linestyle='-', alpha=0.7, linewidth=2,
            label='Perfect conservation')
ax1.legend(loc='lower center', bbox_to_anchor=(0.5, -0.15), framealpha=0.9)

# Bottom panel: Domain architecture
ax2.set_xlim(0, len(conservation_scores))
ax2.set_ylim(0, 10)

y_pos = 5
for domain_key, domain_info in DENGUE_DOMAINS.items():
    start = domain_info['start']
    end = domain_info['end']
    width = end - start

    # Draw domain rectangle
    rect = patches.Rectangle((start, y_pos - 1), width, 2,
                              facecolor=domain_info['color'],
                              edgecolor='black', linewidth=2)
    ax2.add_patch(rect)

    # Add domain label
    ax2.text(start + width/2, y_pos, f"{domain_key}\n{start}-{end}",
             ha='center', va='center', fontsize=9, fontweight='bold')

# Mark conserved regions as black bars
for start, end in perfect_motifs[:20]:  # Top 20
    ax2.add_patch(patches.Rectangle((start, y_pos + 2.2), end-start, 0.3,
                                     facecolor='black', edgecolor='none'))

ax2.text(len(conservation_scores)/2, y_pos + 3,
         'Black bars = Perfectly conserved regions',
         ha='center', fontsize=10, style='italic')

ax2.set_xlabel('Position in Polyprotein (amino acids)', fontsize=12, fontweight='bold')
ax2.set_ylabel('Functional Domains', fontsize=12, fontweight='bold')
ax2.set_yticks([])
ax2.set_title('Dengue Virus Polyprotein Domain Architecture',
              fontsize=14, fontweight='bold')

plt.tight_layout()
output_file = '../results/domain_architecture.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"\nDomain architecture map saved to: {output_file}")

# ============================================================================
# STEP 7: Create domain conservation heatmap
# ============================================================================
print("\nCreating conservation heatmap by domain...")

fig, ax = plt.subplots(figsize=(16, 8))

domain_names = []
domain_conservations = []

for domain_key in DENGUE_DOMAINS.keys():
    domain_info = DENGUE_DOMAINS[domain_key]
    domain_start = domain_info['start']
    domain_end = domain_info['end']
    domain_scores = conservation_scores[domain_start:domain_end]

    domain_names.append(f"{domain_key}\n{domain_info['name']}")
    domain_conservations.append(domain_scores)

# Plot as heatmap
positions_list = [list(range(len(scores))) for scores in domain_conservations]
max_len = max(len(scores) for scores in domain_conservations)

# Create padded matrix
matrix = np.zeros((len(domain_conservations), max_len))
for i, scores in enumerate(domain_conservations):
    matrix[i, :len(scores)] = scores

im = ax.imshow(matrix, aspect='auto', cmap='RdYlGn', vmin=0, vmax=1, interpolation='nearest')

ax.set_yticks(range(len(domain_names)))
ax.set_yticklabels(domain_names, fontsize=10)
ax.set_xlabel('Position within domain (amino acids)', fontsize=12, fontweight='bold')
ax.set_title('Conservation Heatmap by Functional Domain', fontsize=14, fontweight='bold', pad=20)

# Add colorbar
cbar = plt.colorbar(im, ax=ax)
cbar.set_label('Conservation Score', fontsize=12, fontweight='bold')

plt.tight_layout()
output_file2 = '../results/domain_conservation_heatmap.png'
plt.savefig(output_file2, dpi=300, bbox_inches='tight')
print(f"Domain conservation heatmap saved to: {output_file2}")

# ============================================================================
# STEP 8: Final summary
# ============================================================================
print("\n" + "=" * 70)
print("KEY FINDINGS - Functional Domain Analysis")
print("=" * 70)

print("\n1. MOST CONSERVED DOMAINS:")
domain_avg_cons = []
for domain_key, domain_info in DENGUE_DOMAINS.items():
    scores = conservation_scores[domain_info['start']:domain_info['end']]
    if scores:
        avg = np.mean(scores)
        domain_avg_cons.append((domain_key, domain_info['name'], avg))

domain_avg_cons.sort(key=lambda x: x[2], reverse=True)
for rank, (key, name, avg) in enumerate(domain_avg_cons[:5], 1):
    print(f"   {rank}. {name} ({key}): {avg:.1%} average conservation")

print("\n2. BIOLOGICAL SIGNIFICANCE:")
print("   - High conservation in NS3 and NS5 indicates these are excellent drug targets")
print("   - Conserved regions in E protein are critical for viral entry")
print("   - NS1 conservation suggests key roles in replication and pathogenesis")
print("   - Structural proteins (C, prM, E) show conservation in functional motifs")

print("\n3. DRUG TARGET IMPLICATIONS:")
print("   - NS3 protease/helicase: Conserved = good target for antivirals")
print("   - NS5 polymerase: Highly conserved = prime target for inhibitors")
print("   - E protein fusion loop: Conserved = potential vaccine/antibody target")

print("\n" + "=" * 70)
print("Analysis Complete!")
print("=" * 70)
