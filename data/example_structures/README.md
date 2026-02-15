# Example Structures

This directory is for storing example protein structure files (PDB format).

## Downloading Structures

Structure files can be large and change over time, so we don't include them directly. Instead, download them as needed.

### From PDB (Experimental Structures)

```python
from lib.structure_utils import fetch_pdb_structure

# Download and save a structure
pdb_text = fetch_pdb_structure('1LZ1')  # Lysozyme
with open('1LZ1.pdb', 'w') as f:
    f.write(pdb_text)
```

Or use the command line:
```bash
curl -o 1LZ1.pdb https://files.rcsb.org/download/1LZ1.pdb
```

### From AlphaFold Database (Predictions)

```python
from lib.structure_utils import fetch_alphafold_structure

# Download AlphaFold prediction
pdb_text = fetch_alphafold_structure('P61626')  # Lysozyme
with open('AF-P61626-F1-model_v4.pdb', 'w') as f:
    f.write(pdb_text)
```

Or use the command line:
```bash
curl -o AF-P61626-F1.pdb https://alphafold.ebi.ac.uk/files/AF-P61626-F1-model_v4.pdb
```

## Recommended Structures

| PDB ID | Protein | Description |
|--------|---------|-------------|
| 1LZ1 | Lysozyme | High-resolution crystal structure |
| 1HHO | Hemoglobin | Oxy-hemoglobin tetramer |
| 2HHB | Hemoglobin | Deoxy-hemoglobin |
| 1HHP | HIV Protease | With inhibitor bound |
| 6M0J | Spike RBD + ACE2 | SARS-CoV-2 complex |
| 1TUP | p53 + DNA | Transcription factor-DNA complex |

## File Naming

We recommend using this naming convention:
- Experimental: `{PDB_ID}.pdb` (e.g., `1LZ1.pdb`)
- AlphaFold: `AF-{UniProt}-F1-model_v4.pdb` (e.g., `AF-P61626-F1-model_v4.pdb`)

## Storage Notes

- PDB files are text format, typically 100KB - 10MB
- Consider compressing if storing many structures
- The `.gitignore` excludes `*.pdb` files by default to keep the repo small
