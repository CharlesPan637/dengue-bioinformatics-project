#!/usr/bin/env python3
"""
Complete Re-analysis with Full-Length Sequences
Reruns all analyses with the complete 4-serotype dataset
"""

import subprocess
import sys
import os

print("=" * 70)
print("COMPLETE RE-ANALYSIS PIPELINE")
print("Using: dengue_complete_polyproteins.fasta")
print("=" * 70)

# Change to scripts directory
os.chdir('/root/claudeproject/scripts')

analyses = [
    {
        'name': 'Visualization',
        'script': 'visualize_alignment.py',
        'input': '../results/dengue_complete_alignment.aln',
        'description': 'Creating color-coded alignment visualizations'
    },
    {
        'name': 'Conservation Analysis',
        'script': 'analyze_conservation.py',
        'input': '../results/dengue_complete_alignment.aln',
        'description': 'Identifying conserved regions and motifs'
    },
    {
        'name': 'Functional Domains',
        'script': 'identify_domains.py',
        'input': '../results/dengue_complete_alignment.aln',
        'description': 'Mapping conserved regions to functional domains'
    }
]

# Update scripts to use new alignment file
print("\n" + "=" * 70)
print("Step 1: Updating Scripts")
print("=" * 70)

for analysis in analyses:
    script_path = analysis['script']
    print(f"\nUpdating {script_path}...")

    # Read the script
    with open(script_path, 'r') as f:
        content = f.read()

    # Replace the old alignment file reference with new one
    updated_content = content.replace(
        'dengue_ns1_alignment.aln',
        'dengue_complete_alignment.aln'
    )

    # Write back
    with open(script_path, 'w') as f:
        f.write(updated_content)

    print(f"  ✓ Updated to use complete dataset")

print("\n" + "=" * 70)
print("Step 2: Running Analyses")
print("=" * 70)

failed = []

for i, analysis in enumerate(analyses, 1):
    print(f"\n[{i}/{len(analyses)}] {analysis['name']}")
    print(f"{'='*70}")
    print(f"Description: {analysis['description']}")
    print(f"Script: {analysis['script']}")
    print()

    try:
        # Run the script
        result = subprocess.run(
            ['python3', analysis['script']],
            capture_output=True,
            text=True,
            timeout=120
        )

        if result.returncode == 0:
            print(f"✓ {analysis['name']} completed successfully")
            # Show last few lines of output
            output_lines = result.stdout.strip().split('\n')
            print("\nKey output:")
            for line in output_lines[-5:]:
                print(f"  {line}")
        else:
            print(f"✗ {analysis['name']} failed")
            print(f"Error: {result.stderr[:200]}")
            failed.append(analysis['name'])

    except subprocess.TimeoutExpired:
        print(f"✗ {analysis['name']} timed out")
        failed.append(analysis['name'])
    except Exception as e:
        print(f"✗ {analysis['name']} error: {e}")
        failed.append(analysis['name'])

print("\n" + "=" * 70)
print("ANALYSIS COMPLETE")
print("=" * 70)

if not failed:
    print("\n✓ All analyses completed successfully!")
else:
    print(f"\n✗ {len(failed)} analyses failed:")
    for name in failed:
        print(f"  - {name}")

print("\n" + "=" * 70)
print("Generated Files")
print("=" * 70)
print("\nNew visualizations and results are in:")
print("  /root/claudeproject/results/")
print("\nGenerated files:")
print("  - alignment_visualization.png (updated)")
print("  - alignment_full_view.png (updated)")
print("  - conservation_map.png (updated)")
print("  - conserved_region_detail.png (updated)")
print("  - domain_architecture.png (updated)")
print("  - domain_conservation_heatmap.png (updated)")
print("  - dengue_complete_alignment.aln (new)")

print("\n" + "=" * 70)
