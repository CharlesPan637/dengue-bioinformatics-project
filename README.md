# Dengue Virus NS1 Protein Sequence Analysis

A beginner-friendly bioinformatics project that downloads and analyzes Dengue virus NS1 protein sequences using Python and Biopython.

## What This Project Does

This project demonstrates basic bioinformatics workflows:
1. Downloads Dengue virus NS1 protein sequences from NCBI database
2. Saves sequences in FASTA format
3. Performs multiple sequence alignment
4. Analyzes sequence similarity

## Project Structure

```
claudeproject/
├── README.md                   # This file
├── requirements.txt            # Python dependencies
├── scripts/
│   └── dengue_analysis.py     # Main analysis script
├── data/
│   └── (downloaded sequences will be saved here)
└── results/
    └── (alignment results will be saved here)
```

## Prerequisites

1. **Python 3.7 or higher**
   - Check your version: `python3 --version`

2. **pip** (Python package installer)
   - Usually comes with Python

3. **ClustalW** (for sequence alignment)
   - Ubuntu/Debian: `sudo apt-get install clustalw`
   - macOS: `brew install clustalw`
   - Windows: Download from http://www.clustal.org/

## Installation

### Step 1: Install Python dependencies

Open your terminal in the project directory and run:

```bash
pip install -r requirements.txt
```

Or if you're using Python 3 explicitly:

```bash
pip3 install -r requirements.txt
```

This will install Biopython, which provides tools for biological computation.

### Step 2: Verify ClustalW installation

Check if ClustalW is installed:

```bash
clustalw2 -help
```

or try:

```bash
clustalw -help
```

If you see help text, ClustalW is installed correctly.

**Note:** If ClustalW is not available, the script will still download sequences but won't perform alignment.

## Usage

### Run the analysis script

Navigate to the scripts directory:

```bash
cd scripts
```

Run the Python script:

```bash
python3 dengue_analysis.py
```

### What the script does:

1. **Downloads sequences** - Fetches 4 Dengue virus NS1 protein sequences (one from each serotype)
2. **Saves to file** - Stores sequences in `data/dengue_ns1_sequences.fasta`
3. **Shows information** - Displays sequence details (ID, length, preview)
4. **Aligns sequences** - Uses ClustalW to align the sequences
5. **Calculates identity** - Shows how similar the sequences are to each other

### Expected output:

The script will create:
- `data/dengue_ns1_sequences.fasta` - Downloaded protein sequences
- `results/dengue_ns1_alignment.aln` - Alignment results

## Understanding the Output

### FASTA Format
The `.fasta` file contains sequences in this format:
```
>ID Description
SEQUENCE
```

### Alignment File
The `.aln` file shows aligned sequences with:
- `*` = identical amino acids at that position
- `:` = similar amino acids
- `.` = weakly similar amino acids
- ` ` = different amino acids

### Identity Percentage
Shows how similar sequences are to each other. Higher percentage = more similar.

## Learning Points

### Key Concepts Demonstrated:

1. **NCBI Entrez** - Accessing biological databases programmatically
2. **FASTA Format** - Standard format for biological sequences
3. **Multiple Sequence Alignment** - Comparing multiple sequences simultaneously
4. **Sequence Identity** - Measuring similarity between sequences

### Code Structure:

- **Imports** - Loading required libraries
- **Configuration** - Setting up NCBI access
- **Data Download** - Using APIs to fetch data
- **File I/O** - Reading and writing files
- **Error Handling** - Managing potential problems
- **Analysis** - Processing and interpreting data

## Troubleshooting

### "ModuleNotFoundError: No module named 'Bio'"
- Solution: Install Biopython with `pip install biopython`

### "ClustalW is not installed"
- The script will still download sequences
- Install ClustalW following the instructions in Prerequisites

### "HTTP Error 429: Too Many Requests"
- NCBI limits request frequency
- Wait a few minutes and try again
- Make sure you've set your email in the script

### "Invalid email address"
- Open `scripts/dengue_analysis.py`
- Change `Entrez.email = "your.email@example.com"` to your real email
- This is required by NCBI's usage policy

## Next Steps to Learn More

1. **Modify the sequences**: Change `accession_numbers` list to download different sequences
2. **Add more analysis**: Calculate GC content, find conserved regions
3. **Visualize results**: Use matplotlib to create sequence plots
4. **Try different viruses**: Search NCBI for other viral proteins

## Useful Resources

- **Biopython Tutorial**: https://biopython.org/wiki/Documentation
- **NCBI Database**: https://www.ncbi.nlm.nih.gov/
- **Python for Biologists**: https://pythonforbiologists.com/
- **Rosalind Problems**: http://rosalind.info/ (Practice bioinformatics)

## About Dengue Virus NS1 Protein

NS1 (Non-Structural protein 1) is an important protein in Dengue virus:
- Helps the virus replicate inside cells
- Used as a biomarker for Dengue diagnosis
- Dengue has 4 serotypes (DENV-1, DENV-2, DENV-3, DENV-4)
- Understanding NS1 differences helps in vaccine development

## License

This is an educational project for learning purposes.

## Questions or Issues?

If you encounter problems:
1. Check that all prerequisites are installed
2. Verify your internet connection (for downloading sequences)
3. Read error messages carefully - they often explain the problem
4. Try the troubleshooting section above

Happy learning!
