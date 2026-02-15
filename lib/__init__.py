"""
AlphaFold Educational Curriculum - Reusable Library

This library provides utility functions for working with protein sequences,
structures, and visualizations in the educational notebooks.
"""

from .sequence_utils import (
    fetch_uniprot_sequence,
    parse_fasta,
    validate_sequence,
    get_amino_acid_properties,
    sequence_to_one_letter,
    sequence_to_three_letter,
)

from .structure_utils import (
    fetch_alphafold_structure,
    fetch_pdb_structure,
    parse_pdb,
    extract_plddt_scores,
    extract_pae_matrix,
    calculate_rmsd,
    get_secondary_structure,
)

from .visualization import (
    show_structure_3d,
    plot_plddt,
    plot_pae_heatmap,
    color_by_plddt,
    highlight_residues,
    compare_structures_3d,
    plot_ramachandran,
)

__version__ = "1.0.0"
__author__ = "AlphaFold Educational Curriculum"
