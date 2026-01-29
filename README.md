# Plasmid Builder

A Python-based bioinformatics tool for constructing synthetic plasmids by identifying optimal replication origins (ori) from genomic sequences and assembling them with specified genetic markers.

## Overview

The Plasmid Builder project automates the design and construction of synthetic plasmids by:

1. **Identifying origin of replication (ori)** from genomic sequences using GC-skew analysis and motif scoring
2. **Parsing design specifications** to define which genetic markers should be included
3. **Assembling plasmid sequences** with selected restriction sites and resistance markers
4. **Exporting final sequences** in FASTA format

## Project Structure

```
Plasmid_builder/
├── plasmid.py              # Main plasmid construction script
├── marker.py               # Genetic marker and restriction site definitions
├── test_design.txt        # Example design specification file
├── test.fa                 # Example input genome sequence (FASTA)
├── output.fa               # Generated plasmid output (FASTA)
└── README.md               # This file
```

## Files Description

### `plasmid.py`

The main module containing core functionality:

- **`read_fasta(path)`**: Reads DNA sequences from FASTA files
- **`parse_design(design_file)`**: Parses design specifications and retrieves marker sequences
- **`find_ori_region(seq, window=5000, step=500, flank=5000)`**: Identifies origin of replication using GC-skew cumulative analysis
- **`score_window(seq)`**: Scores a DNA window based on AT content and DnaA box motifs
- **`extract_best_ori(seq, window=500, step=50)`**: Finds the highest-scoring ori region within a sequence
- **`find_chromosomal_ori(genome)`**: Combines ori detection methods to find the optimal ori
- **`build_plasmid(genome_fa, design_file, output_fa)`**: Main function that orchestrates plasmid construction

### `marker.py`

Defines genetic markers and restriction enzyme recognition sites:

- **MARKERS dictionary**: Contains 15 restriction enzyme sites and 3 functional sequences:
  - Restriction enzymes: EcoRI, BamHI, HindIII, PstI, KpnI, SacI, SalI, XbaI, SmaI, NotI, BsaI, Eco31I, BbsI, BpiI, BsmBI, Esp3I
  - Functional sequences: Ampicillin resistance gene, lacZ-alpha for blue-white selection, pMB1 ori
- **`get_marker_sequence(marker_name)`**: Returns the DNA sequence for a specified marker or generates a random sequence if not found

### `test_design.txt`

CSV-format file specifying which genetic markers to include in the plasmid:

```
BamHI_site, BamHI
HindIII_site, HindIII
Ampicillin_resistance, Ampicillin
lacZ_alpha, lacZ_alpha
...
```

## Usage

### Command Line

```bash
python plasmid.py [genome_file] [design_file] [output_file]
```

**Parameters:**

- `genome_file`: Path to input genome in FASTA format (default: `test.fa`)
- `design_file`: Path to design specifications (default: `Design_pUC19.txt`)
- `output_file`: Path for output plasmid FASTA (default: `output.fa`)

### Example

```bash
python plasmid.py test.fa Design_pUC19.txt output.fa
```

### Python Module

```python
from plasmid import build_plasmid

build_plasmid('genome.fa', 'design.txt', 'plasmid.fa')
```

## How It Works

### 1. Origin of Replication (ori) Detection

The tool identifies ori regions using a two-step approach:

**Step 1: GC-Skew Analysis**

- Calculates the cumulative GC-skew across the genome using sliding windows
- Identifies the region with minimum cumulative skew (typically marks ori)
- Formula: skew = (G - C) / (G + C)

**Step 2: DnaA Box Scoring**

- Searches for DnaA box motifs (A-box consensus sequences)
- Scores windows based on:
  - AT content (2x weight)
  - Number of detected DnaA boxes (5x weight)
- Returns the highest-scoring window as the ori

### 2. Design Parsing

- Reads CSV design file
- For each marker specified, retrieves the corresponding DNA sequence
- Generates random 20-50 bp spacer sequences between markers

### 3. Plasmid Assembly

- Combines ori with all designed genetic elements
- Outputs final sequence in FASTA format (60 bp per line)

## Dependencies

- Python 3.x
- Standard library modules: `sys`, `random`
- No external packages required

## Example Workflow

```bash
# Build a plasmid with specified markers
python plasmid.py test.fa Design_pUC19.txt output.fa

# Check the output
type output.fa
```

The output will be a FASTA file with the synthetic plasmid sequence:

```
>Synthetic_Plasmid
ATGCGTACGTACGTAGCTAGCTAGCTAGC...
TAGCTAGCTAGCTAGCTAGCTAGCTAGCT...
```

## Features

✓ Automated ori detection from genomic sequences  
✓ Restriction enzyme site database  
✓ Flexible marker selection and assembly  
✓ Random spacer sequence generation  
✓ FASTA format output  
✓ Command-line and Python module interfaces

## Notes

- The tool generates random spacer sequences between markers for genetic diversity
- Default parameters are optimized for bacterial plasmid detection
- Custom DnaA box motifs can be added to the `DNA_A_BOXES` list in `plasmid.py`
- Marker sequences in `marker.py` can be customized for different organisms or applications

## Future Enhancements

- Support for multiple ori types (circular vs. linear)
- Integration with sequence validation tools
- Codon optimization
- Advanced constraint checking
- GUI interface

## Author

Created for synthetic biology and bioinformatics projects.

---
