"""
Visualization Utilities

Functions for creating visualizations of protein structures and analysis results.
Designed for use in Jupyter notebooks, especially Google Colab.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from typing import Dict, List, Optional, Tuple, Union

# Try to import py3Dmol (may not be available in all environments)
try:
    import py3Dmol
    PY3DMOL_AVAILABLE = True
except ImportError:
    PY3DMOL_AVAILABLE = False


# AlphaFold pLDDT color scheme
PLDDT_COLORS = {
    'very_high': '#0053D6',  # Blue (> 90)
    'confident': '#65CBF3',   # Light blue (70-90)
    'low': '#FFDB13',         # Yellow (50-70)
    'very_low': '#FF7D45',    # Orange (< 50)
}


def show_structure_3d(
    pdb_text: str,
    style: str = 'cartoon',
    color: str = 'spectrum',
    width: int = 800,
    height: int = 600,
    background: str = 'white',
    show_surface: bool = False,
    surface_opacity: float = 0.5,
) -> 'py3Dmol.view':
    """
    Display a 3D protein structure in a Jupyter notebook.

    Parameters
    ----------
    pdb_text : str
        PDB file contents as a string
    style : str
        Visualization style: 'cartoon', 'stick', 'sphere', 'line'
    color : str
        Coloring scheme: 'spectrum', 'chain', 'ss', 'residue', or a color name
    width : int
        Viewer width in pixels
    height : int
        Viewer height in pixels
    background : str
        Background color
    show_surface : bool
        Whether to show molecular surface
    surface_opacity : float
        Surface transparency (0-1)

    Returns
    -------
    py3Dmol.view
        The 3D viewer object (for further customization)

    Examples
    --------
    >>> view = show_structure_3d(pdb_text, style='cartoon', color='spectrum')
    >>> view.show()

    Notes
    -----
    Requires py3Dmol to be installed. In Google Colab, install with:
    !pip install py3Dmol
    """
    if not PY3DMOL_AVAILABLE:
        raise ImportError(
            "py3Dmol is not installed. Install it with: pip install py3Dmol"
        )

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, 'pdb')

    # Set up style
    style_spec = {}
    if style == 'cartoon':
        style_spec = {'cartoon': {'color': color}}
    elif style == 'stick':
        style_spec = {'stick': {'color': color}}
    elif style == 'sphere':
        style_spec = {'sphere': {'color': color}}
    elif style == 'line':
        style_spec = {'line': {'color': color}}

    # Apply coloring
    if color == 'spectrum':
        style_spec[style] = {'color': 'spectrum'}
    elif color == 'chain':
        style_spec[style] = {'colorscheme': 'chain'}
    elif color == 'ss':
        style_spec[style] = {'colorscheme': 'ssJmol'}
    elif color == 'residue':
        style_spec[style] = {'colorscheme': 'amino'}

    view.setStyle(style_spec)

    # Add surface if requested
    if show_surface:
        view.addSurface(
            py3Dmol.VDW,
            {'opacity': surface_opacity, 'color': 'white'}
        )

    view.setBackgroundColor(background)
    view.zoomTo()

    return view


def color_by_plddt(
    pdb_text: str,
    width: int = 800,
    height: int = 600,
) -> 'py3Dmol.view':
    """
    Display structure colored by pLDDT confidence scores.

    Uses the AlphaFold color scheme:
    - Blue (> 90): Very high confidence
    - Light blue (70-90): Confident
    - Yellow (50-70): Low confidence
    - Orange (< 50): Very low confidence

    Parameters
    ----------
    pdb_text : str
        PDB file contents (with pLDDT in B-factor column)
    width : int
        Viewer width in pixels
    height : int
        Viewer height in pixels

    Returns
    -------
    py3Dmol.view
        The 3D viewer object

    Examples
    --------
    >>> view = color_by_plddt(alphafold_pdb)
    >>> view.show()
    """
    if not PY3DMOL_AVAILABLE:
        raise ImportError("py3Dmol is not installed")

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, 'pdb')

    # Color by B-factor (pLDDT) ranges
    view.setStyle(
        {'cartoon': {'colorscheme': {
            'prop': 'b',
            'gradient': 'roygb',
            'min': 0,
            'max': 100
        }}}
    )

    view.setBackgroundColor('white')
    view.zoomTo()

    return view


def highlight_residues(
    pdb_text: str,
    residues: List[int],
    chain: str = 'A',
    highlight_color: str = 'red',
    highlight_style: str = 'stick',
    width: int = 800,
    height: int = 600,
) -> 'py3Dmol.view':
    """
    Display structure with specific residues highlighted.

    Parameters
    ----------
    pdb_text : str
        PDB file contents
    residues : list
        List of residue numbers to highlight
    chain : str
        Chain ID containing the residues
    highlight_color : str
        Color for highlighted residues
    highlight_style : str
        Style for highlighted residues: 'stick', 'sphere', 'cartoon'
    width : int
        Viewer width
    height : int
        Viewer height

    Returns
    -------
    py3Dmol.view
        The 3D viewer object

    Examples
    --------
    >>> # Highlight active site residues
    >>> view = highlight_residues(pdb_text, [45, 67, 89], highlight_color='red')
    >>> view.show()
    """
    if not PY3DMOL_AVAILABLE:
        raise ImportError("py3Dmol is not installed")

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, 'pdb')

    # Base style - gray cartoon
    view.setStyle({'cartoon': {'color': 'lightgray'}})

    # Highlight specific residues
    for res in residues:
        selection = {'chain': chain, 'resi': res}
        if highlight_style == 'stick':
            view.addStyle(selection, {'stick': {'color': highlight_color}})
        elif highlight_style == 'sphere':
            view.addStyle(selection, {'sphere': {'color': highlight_color, 'radius': 0.5}})
        elif highlight_style == 'cartoon':
            view.setStyle(selection, {'cartoon': {'color': highlight_color}})

    view.setBackgroundColor('white')
    view.zoomTo()

    return view


def compare_structures_3d(
    pdb_text1: str,
    pdb_text2: str,
    label1: str = 'Structure 1',
    label2: str = 'Structure 2',
    color1: str = 'blue',
    color2: str = 'red',
    width: int = 800,
    height: int = 600,
) -> 'py3Dmol.view':
    """
    Display two structures superimposed for comparison.

    Parameters
    ----------
    pdb_text1 : str
        First PDB file contents
    pdb_text2 : str
        Second PDB file contents
    label1 : str
        Label for first structure
    label2 : str
        Label for second structure
    color1 : str
        Color for first structure
    color2 : str
        Color for second structure
    width : int
        Viewer width
    height : int
        Viewer height

    Returns
    -------
    py3Dmol.view
        The 3D viewer object

    Examples
    --------
    >>> view = compare_structures_3d(predicted_pdb, experimental_pdb,
    ...                               'AlphaFold', 'Crystal Structure')
    >>> view.show()
    """
    if not PY3DMOL_AVAILABLE:
        raise ImportError("py3Dmol is not installed")

    view = py3Dmol.view(width=width, height=height)

    # Add both structures
    view.addModel(pdb_text1, 'pdb')
    view.addModel(pdb_text2, 'pdb')

    # Style each structure differently
    view.setStyle({'model': 0}, {'cartoon': {'color': color1}})
    view.setStyle({'model': 1}, {'cartoon': {'color': color2, 'opacity': 0.7}})

    view.setBackgroundColor('white')
    view.zoomTo()

    return view


def plot_plddt(
    plddt_scores: Union[List[float], Dict[str, List[float]]],
    title: str = 'pLDDT Confidence Scores',
    figsize: Tuple[int, int] = (12, 4),
    show_thresholds: bool = True,
) -> plt.Figure:
    """
    Plot pLDDT scores along the sequence.

    Parameters
    ----------
    plddt_scores : list or dict
        pLDDT scores as a list or dict of {chain: scores}
    title : str
        Plot title
    figsize : tuple
        Figure size (width, height)
    show_thresholds : bool
        Whether to show confidence threshold lines

    Returns
    -------
    matplotlib.Figure
        The figure object

    Examples
    --------
    >>> fig = plot_plddt(scores['A'])
    >>> plt.show()
    """
    fig, ax = plt.subplots(figsize=figsize)

    # Handle dict input
    if isinstance(plddt_scores, dict):
        for chain, scores in plddt_scores.items():
            residue_nums = range(1, len(scores) + 1)
            ax.plot(residue_nums, scores, label=f'Chain {chain}', linewidth=1.5)
        ax.legend()
    else:
        residue_nums = range(1, len(plddt_scores) + 1)
        ax.plot(residue_nums, plddt_scores, color='#1f77b4', linewidth=1.5)

    # Add threshold lines
    if show_thresholds:
        ax.axhline(y=90, color=PLDDT_COLORS['very_high'], linestyle='--',
                   alpha=0.7, label='Very high (>90)')
        ax.axhline(y=70, color=PLDDT_COLORS['confident'], linestyle='--',
                   alpha=0.7, label='Confident (>70)')
        ax.axhline(y=50, color=PLDDT_COLORS['low'], linestyle='--',
                   alpha=0.7, label='Low (>50)')

        # Add colored background regions
        ax.axhspan(90, 100, alpha=0.1, color=PLDDT_COLORS['very_high'])
        ax.axhspan(70, 90, alpha=0.1, color=PLDDT_COLORS['confident'])
        ax.axhspan(50, 70, alpha=0.1, color=PLDDT_COLORS['low'])
        ax.axhspan(0, 50, alpha=0.1, color=PLDDT_COLORS['very_low'])

    ax.set_xlabel('Residue Number', fontsize=12)
    ax.set_ylabel('pLDDT Score', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.set_ylim(0, 100)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    return fig


def plot_pae_heatmap(
    pae_matrix: np.ndarray,
    title: str = 'Predicted Aligned Error (PAE)',
    figsize: Tuple[int, int] = (10, 8),
    cmap: str = 'Greens_r',
    vmax: float = 30,
    show_domains: bool = False,
    domain_boundaries: List[int] = None,
) -> plt.Figure:
    """
    Plot PAE matrix as a heatmap.

    Parameters
    ----------
    pae_matrix : numpy.ndarray
        2D PAE matrix
    title : str
        Plot title
    figsize : tuple
        Figure size
    cmap : str
        Colormap name (Greens_r matches AlphaFold style)
    vmax : float
        Maximum value for color scale
    show_domains : bool
        Whether to show domain boundaries
    domain_boundaries : list
        List of residue numbers where domains start

    Returns
    -------
    matplotlib.Figure
        The figure object

    Examples
    --------
    >>> fig = plot_pae_heatmap(pae_matrix)
    >>> plt.show()

    Notes
    -----
    PAE interpretation:
    - Green (low PAE): High confidence in relative position
    - White (high PAE): Low confidence in relative position
    - Diagonal blocks: Domains with well-defined internal structure
    - Off-diagonal blocks: Domains with well-defined relative orientation
    """
    fig, ax = plt.subplots(figsize=figsize)

    im = ax.imshow(pae_matrix, cmap=cmap, vmin=0, vmax=vmax)

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('Predicted Aligned Error (Å)', fontsize=11)

    # Add domain boundaries if provided
    if show_domains and domain_boundaries:
        for boundary in domain_boundaries:
            ax.axhline(y=boundary - 0.5, color='red', linestyle='-', linewidth=2)
            ax.axvline(x=boundary - 0.5, color='red', linestyle='-', linewidth=2)

    ax.set_xlabel('Scored Residue', fontsize=12)
    ax.set_ylabel('Aligned Residue', fontsize=12)
    ax.set_title(title, fontsize=14)

    plt.tight_layout()
    return fig


def plot_ramachandran(
    phi_angles: List[float],
    psi_angles: List[float],
    title: str = 'Ramachandran Plot',
    figsize: Tuple[int, int] = (8, 8),
) -> plt.Figure:
    """
    Create a Ramachandran plot of backbone dihedral angles.

    Parameters
    ----------
    phi_angles : list
        List of phi angles in degrees
    psi_angles : list
        List of psi angles in degrees
    title : str
        Plot title
    figsize : tuple
        Figure size

    Returns
    -------
    matplotlib.Figure
        The figure object

    Examples
    --------
    >>> fig = plot_ramachandran(phi, psi)
    >>> plt.show()

    Notes
    -----
    The Ramachandran plot shows allowed regions for backbone conformations:
    - Most populated: alpha helix (~-60, -50) and beta sheet (~-120, 120)
    - Glycine can occupy more regions due to lack of side chain
    - Proline is restricted due to cyclic side chain
    """
    fig, ax = plt.subplots(figsize=figsize)

    # Add favored regions (approximate)
    # Beta sheet region
    ax.add_patch(plt.Rectangle((-180, 90), 180, 90, alpha=0.2, color='blue'))
    ax.add_patch(plt.Rectangle((-180, -180), 180, 90, alpha=0.2, color='blue'))

    # Alpha helix region
    ax.add_patch(plt.Rectangle((-100, -80), 60, 80, alpha=0.2, color='red'))

    # Left-handed helix region
    ax.add_patch(plt.Rectangle((30, 10), 60, 80, alpha=0.2, color='green'))

    # Plot points
    ax.scatter(phi_angles, psi_angles, s=20, alpha=0.6, c='black')

    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xlabel('Phi (φ) Angle (degrees)', fontsize=12)
    ax.set_ylabel('Psi (ψ) Angle (degrees)', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=0.5)
    ax.axvline(x=0, color='gray', linestyle='-', linewidth=0.5)
    ax.grid(True, alpha=0.3)
    ax.set_aspect('equal')

    plt.tight_layout()
    return fig


def plot_sequence_properties(
    sequence: str,
    window_size: int = 10,
    figsize: Tuple[int, int] = (14, 8),
) -> plt.Figure:
    """
    Plot various properties along a protein sequence.

    Parameters
    ----------
    sequence : str
        Amino acid sequence (one-letter codes)
    window_size : int
        Window size for smoothing
    figsize : tuple
        Figure size

    Returns
    -------
    matplotlib.Figure
        The figure object
    """
    # Property scales
    hydrophobicity = {
        'A': 1.8, 'C': 2.5, 'D': -3.5, 'E': -3.5, 'F': 2.8,
        'G': -0.4, 'H': -3.2, 'I': 4.5, 'K': -3.9, 'L': 3.8,
        'M': 1.9, 'N': -3.5, 'P': -1.6, 'Q': -3.5, 'R': -4.5,
        'S': -0.8, 'T': -0.7, 'V': 4.2, 'W': -0.9, 'Y': -1.3
    }

    charge = {
        'A': 0, 'C': 0, 'D': -1, 'E': -1, 'F': 0,
        'G': 0, 'H': 0.5, 'I': 0, 'K': 1, 'L': 0,
        'M': 0, 'N': 0, 'P': 0, 'Q': 0, 'R': 1,
        'S': 0, 'T': 0, 'V': 0, 'W': 0, 'Y': 0
    }

    # Calculate per-residue values
    hydro_values = [hydrophobicity.get(aa, 0) for aa in sequence.upper()]
    charge_values = [charge.get(aa, 0) for aa in sequence.upper()]

    # Smooth with sliding window
    def smooth(values, window):
        smoothed = []
        for i in range(len(values)):
            start = max(0, i - window // 2)
            end = min(len(values), i + window // 2 + 1)
            smoothed.append(np.mean(values[start:end]))
        return smoothed

    hydro_smooth = smooth(hydro_values, window_size)
    charge_smooth = smooth(charge_values, window_size)

    # Create plot
    fig, axes = plt.subplots(2, 1, figsize=figsize, sharex=True)

    residue_nums = range(1, len(sequence) + 1)

    # Hydrophobicity
    axes[0].fill_between(residue_nums, hydro_smooth, 0,
                         where=[h > 0 for h in hydro_smooth],
                         color='orange', alpha=0.5, label='Hydrophobic')
    axes[0].fill_between(residue_nums, hydro_smooth, 0,
                         where=[h <= 0 for h in hydro_smooth],
                         color='blue', alpha=0.5, label='Hydrophilic')
    axes[0].plot(residue_nums, hydro_smooth, color='black', linewidth=1)
    axes[0].axhline(y=0, color='gray', linestyle='-', linewidth=0.5)
    axes[0].set_ylabel('Hydrophobicity')
    axes[0].set_title(f'Sequence Properties (window={window_size})')
    axes[0].legend(loc='upper right')
    axes[0].grid(True, alpha=0.3)

    # Charge
    axes[1].fill_between(residue_nums, charge_smooth, 0,
                         where=[c > 0 for c in charge_smooth],
                         color='blue', alpha=0.5, label='Positive')
    axes[1].fill_between(residue_nums, charge_smooth, 0,
                         where=[c < 0 for c in charge_smooth],
                         color='red', alpha=0.5, label='Negative')
    axes[1].plot(residue_nums, charge_smooth, color='black', linewidth=1)
    axes[1].axhline(y=0, color='gray', linestyle='-', linewidth=0.5)
    axes[1].set_xlabel('Residue Number')
    axes[1].set_ylabel('Charge')
    axes[1].legend(loc='upper right')
    axes[1].grid(True, alpha=0.3)

    plt.tight_layout()
    return fig


def create_plddt_legend(figsize: Tuple[int, int] = (6, 1)) -> plt.Figure:
    """
    Create a standalone pLDDT color legend.

    Returns
    -------
    matplotlib.Figure
        The figure object
    """
    fig, ax = plt.subplots(figsize=figsize)

    # Create color bar segments
    colors = [PLDDT_COLORS['very_low'], PLDDT_COLORS['low'],
              PLDDT_COLORS['confident'], PLDDT_COLORS['very_high']]
    bounds = [0, 50, 70, 90, 100]

    cmap = mcolors.ListedColormap(colors)
    norm = mcolors.BoundaryNorm(bounds, cmap.N)

    cb = plt.colorbar(
        plt.cm.ScalarMappable(cmap=cmap, norm=norm),
        cax=ax,
        orientation='horizontal',
        ticks=bounds
    )
    cb.set_label('pLDDT Confidence Score')

    ax.set_title('AlphaFold Confidence Color Scale', fontsize=10)

    return fig
