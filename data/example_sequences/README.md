# Example Sequences

This directory contains example protein sequences in FASTA format for use in the tutorials.

## Files

| File | Protein | UniProt ID | Length | Notes |
|------|---------|------------|--------|-------|
| `human_lysozyme.fasta` | Lysozyme C | P61626 | 148 aa | Classic small enzyme, well-studied |
| `hemoglobin_alpha.fasta` | Hemoglobin alpha | P69905 | 142 aa | Oxygen carrier |
| `hemoglobin_beta.fasta` | Hemoglobin beta | P68871 | 147 aa | Contains sickle cell mutation site |
| `insulin.fasta` | Insulin | P01308 | 110 aa | Important hormone |

## Usage

These sequences can be used with:

1. **ColabFold** - Copy the sequence (without the header line) into the query field
2. **AlphaFold Server** - Same as ColabFold
3. **Python scripts** - Use the `parse_fasta()` function from `lib/sequence_utils.py`

## FASTA Format

Each file follows the standard FASTA format:
```
>header_line (starts with >)
SEQUENCE...
```

The header line contains:
- `sp` = Swiss-Prot (reviewed entry)
- UniProt accession (e.g., P61626)
- Protein name
- Organism
- Gene name

## Notes

- These are canonical sequences from UniProt
- Sequences include signal peptides where present
- For ColabFold, you may want to remove signal peptides (first ~20-25 residues) for mature protein predictions
