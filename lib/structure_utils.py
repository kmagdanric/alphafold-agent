"""
Structure Utilities

Functions for fetching, parsing, and analyzing protein structures.
Works with PDB files from AlphaFold, ColabFold, and experimental structures.
"""

import json
import requests
import numpy as np
from typing import Dict, List, Optional, Tuple, Union
from pathlib import Path


def fetch_alphafold_structure(uniprot_id: str, version: int = 4) -> str:
    """
    Download a predicted structure from the AlphaFold Database.

    Parameters
    ----------
    uniprot_id : str
        UniProt accession ID (e.g., 'P00533')
    version : int
        AlphaFold DB version (default: 4)

    Returns
    -------
    str
        PDB file contents as a string

    Examples
    --------
    >>> pdb_text = fetch_alphafold_structure('P00533')
    >>> print(pdb_text[:50])
    'HEADER    ...'

    Notes
    -----
    The AlphaFold Database contains predictions for most known proteins.
    Visit https://alphafold.ebi.ac.uk for more information.
    """
    uniprot_id = uniprot_id.strip().upper()
    url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v{version}.pdb"

    response = requests.get(url)
    if response.status_code == 404:
        raise ValueError(f"No AlphaFold structure found for '{uniprot_id}'")
    response.raise_for_status()

    return response.text


def fetch_pdb_structure(pdb_id: str) -> str:
    """
    Download an experimental structure from the RCSB PDB.

    Parameters
    ----------
    pdb_id : str
        4-character PDB ID (e.g., '1HHO' for hemoglobin)

    Returns
    -------
    str
        PDB file contents as a string

    Examples
    --------
    >>> pdb_text = fetch_pdb_structure('1HHO')
    >>> print(pdb_text[:50])
    'HEADER    OXYGEN TRANSPORT...'
    """
    pdb_id = pdb_id.strip().upper()
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

    response = requests.get(url)
    if response.status_code == 404:
        raise ValueError(f"PDB ID '{pdb_id}' not found")
    response.raise_for_status()

    return response.text


def parse_pdb(pdb_text: str) -> Dict:
    """
    Parse a PDB file into a structured dictionary.

    This is a simplified parser for educational purposes.
    For production use, consider using BioPython or MDTraj.

    Parameters
    ----------
    pdb_text : str
        Contents of a PDB file

    Returns
    -------
    dict
        Dictionary with:
        - 'atoms': list of atom records
        - 'residues': list of unique residues
        - 'chains': list of chain IDs
        - 'header': header information

    Examples
    --------
    >>> structure = parse_pdb(pdb_text)
    >>> print(f"Number of atoms: {len(structure['atoms'])}")
    >>> print(f"Chains: {structure['chains']}")
    """
    atoms = []
    residues = []
    chains = set()
    header = {}
    seen_residues = set()

    for line in pdb_text.split('\n'):
        # Parse HEADER
        if line.startswith('HEADER'):
            header['classification'] = line[10:50].strip()
            header['date'] = line[50:59].strip()
            header['pdb_id'] = line[62:66].strip()

        # Parse TITLE
        elif line.startswith('TITLE'):
            if 'title' not in header:
                header['title'] = ''
            header['title'] += line[10:].strip() + ' '

        # Parse ATOM records
        elif line.startswith('ATOM') or line.startswith('HETATM'):
            try:
                atom = {
                    'record_type': line[0:6].strip(),
                    'atom_number': int(line[6:11].strip()),
                    'atom_name': line[12:16].strip(),
                    'residue_name': line[17:20].strip(),
                    'chain_id': line[21].strip() or 'A',
                    'residue_number': int(line[22:26].strip()),
                    'x': float(line[30:38].strip()),
                    'y': float(line[38:46].strip()),
                    'z': float(line[46:54].strip()),
                    'occupancy': float(line[54:60].strip()) if line[54:60].strip() else 1.0,
                    'b_factor': float(line[60:66].strip()) if line[60:66].strip() else 0.0,
                    'element': line[76:78].strip() if len(line) > 76 else '',
                }
                atoms.append(atom)
                chains.add(atom['chain_id'])

                # Track unique residues
                res_key = (atom['chain_id'], atom['residue_number'], atom['residue_name'])
                if res_key not in seen_residues:
                    seen_residues.add(res_key)
                    residues.append({
                        'chain_id': atom['chain_id'],
                        'residue_number': atom['residue_number'],
                        'residue_name': atom['residue_name'],
                    })
            except (ValueError, IndexError):
                continue  # Skip malformed lines

    return {
        'atoms': atoms,
        'residues': sorted(residues, key=lambda r: (r['chain_id'], r['residue_number'])),
        'chains': sorted(list(chains)),
        'header': header,
    }


def extract_plddt_scores(pdb_text: str) -> Dict[str, List[float]]:
    """
    Extract pLDDT (confidence) scores from an AlphaFold PDB file.

    In AlphaFold structures, the B-factor column contains pLDDT scores
    (0-100, higher is more confident).

    Parameters
    ----------
    pdb_text : str
        Contents of an AlphaFold PDB file

    Returns
    -------
    dict
        Dictionary mapping chain IDs to lists of pLDDT scores per residue

    Examples
    --------
    >>> scores = extract_plddt_scores(pdb_text)
    >>> print(f"Average pLDDT: {np.mean(scores['A']):.1f}")

    Notes
    -----
    pLDDT score interpretation:
    - > 90: Very high confidence (blue)
    - 70-90: Confident (cyan)
    - 50-70: Low confidence (yellow)
    - < 50: Very low confidence (orange)
    """
    structure = parse_pdb(pdb_text)

    # Group by chain and residue, taking CA atom's B-factor
    chain_scores = {}

    for atom in structure['atoms']:
        if atom['atom_name'] == 'CA':  # Use alpha carbon
            chain = atom['chain_id']
            if chain not in chain_scores:
                chain_scores[chain] = []
            chain_scores[chain].append(atom['b_factor'])

    return chain_scores


def extract_pae_matrix(json_path: str) -> np.ndarray:
    """
    Extract PAE (Predicted Aligned Error) matrix from ColabFold output.

    Parameters
    ----------
    json_path : str
        Path to the *_scores.json or *_predicted_aligned_error.json file

    Returns
    -------
    numpy.ndarray
        2D array of PAE values (lower is better, in Angstroms)

    Examples
    --------
    >>> pae = extract_pae_matrix('prediction_scores.json')
    >>> print(f"PAE matrix shape: {pae.shape}")
    >>> print(f"Average PAE: {pae.mean():.2f} Å")

    Notes
    -----
    PAE[i][j] represents the expected position error at residue j
    if residue i is aligned. Low PAE between residues suggests they
    have a well-defined relative position.
    """
    with open(json_path, 'r') as f:
        data = json.load(f)

    # Handle different JSON formats
    if 'pae' in data:
        # ColabFold format
        pae = np.array(data['pae'])
    elif 'predicted_aligned_error' in data:
        # AlphaFold DB format
        pae = np.array(data['predicted_aligned_error'])
    elif isinstance(data, list) and 'predicted_aligned_error' in data[0]:
        # Another common format
        pae = np.array(data[0]['predicted_aligned_error'])
    else:
        raise ValueError("Could not find PAE data in JSON file")

    return pae


def get_secondary_structure(pdb_text: str) -> Dict[str, List[str]]:
    """
    Extract secondary structure assignments from a PDB file.

    Parameters
    ----------
    pdb_text : str
        Contents of a PDB file with HELIX/SHEET records

    Returns
    -------
    dict
        Dictionary mapping chain IDs to lists of secondary structure
        codes ('H' for helix, 'E' for sheet, 'C' for coil)

    Notes
    -----
    Many PDB files include HELIX and SHEET records that define
    secondary structure. AlphaFold predictions may not include these,
    so you might need to use DSSP or similar tools for assignment.
    """
    structure = parse_pdb(pdb_text)

    # Initialize with coil
    ss_assignments = {}
    for res in structure['residues']:
        chain = res['chain_id']
        if chain not in ss_assignments:
            ss_assignments[chain] = {}
        ss_assignments[chain][res['residue_number']] = 'C'

    # Parse HELIX records
    for line in pdb_text.split('\n'):
        if line.startswith('HELIX'):
            try:
                chain = line[19].strip() or 'A'
                start = int(line[21:25].strip())
                end = int(line[33:37].strip())
                if chain in ss_assignments:
                    for i in range(start, end + 1):
                        if i in ss_assignments[chain]:
                            ss_assignments[chain][i] = 'H'
            except (ValueError, IndexError):
                continue

    # Parse SHEET records
    for line in pdb_text.split('\n'):
        if line.startswith('SHEET'):
            try:
                chain = line[21].strip() or 'A'
                start = int(line[22:26].strip())
                end = int(line[33:37].strip())
                if chain in ss_assignments:
                    for i in range(start, end + 1):
                        if i in ss_assignments[chain]:
                            ss_assignments[chain][i] = 'E'
            except (ValueError, IndexError):
                continue

    # Convert to lists
    result = {}
    for chain in ss_assignments:
        residue_nums = sorted(ss_assignments[chain].keys())
        result[chain] = [ss_assignments[chain][i] for i in residue_nums]

    return result


def calculate_rmsd(coords1: np.ndarray, coords2: np.ndarray) -> float:
    """
    Calculate RMSD between two sets of coordinates.

    RMSD (Root Mean Square Deviation) measures the average distance
    between atoms of two superimposed structures.

    Parameters
    ----------
    coords1 : numpy.ndarray
        First set of coordinates, shape (N, 3)
    coords2 : numpy.ndarray
        Second set of coordinates, shape (N, 3)

    Returns
    -------
    float
        RMSD value in Angstroms

    Examples
    --------
    >>> rmsd = calculate_rmsd(coords1, coords2)
    >>> print(f"RMSD: {rmsd:.2f} Å")

    Notes
    -----
    RMSD interpretation:
    - < 1 Å: Very similar structures
    - 1-2 Å: Similar structures
    - 2-4 Å: Related structures
    - > 4 Å: Different structures

    Note: This function assumes coordinates are already aligned.
    For unaligned structures, use a structural alignment tool first.
    """
    if coords1.shape != coords2.shape:
        raise ValueError("Coordinate arrays must have the same shape")

    diff = coords1 - coords2
    rmsd = np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))
    return rmsd


def get_ca_coordinates(pdb_text: str, chain: str = None) -> Tuple[np.ndarray, List[int]]:
    """
    Extract alpha carbon (CA) coordinates from a PDB file.

    Parameters
    ----------
    pdb_text : str
        Contents of a PDB file
    chain : str, optional
        Specific chain to extract (default: first chain)

    Returns
    -------
    tuple
        (coordinates array shape (N, 3), list of residue numbers)

    Examples
    --------
    >>> coords, residues = get_ca_coordinates(pdb_text)
    >>> print(f"Number of residues: {len(residues)}")
    """
    structure = parse_pdb(pdb_text)

    if chain is None and structure['chains']:
        chain = structure['chains'][0]

    coords = []
    residue_nums = []

    for atom in structure['atoms']:
        if atom['atom_name'] == 'CA':
            if chain is None or atom['chain_id'] == chain:
                coords.append([atom['x'], atom['y'], atom['z']])
                residue_nums.append(atom['residue_number'])

    return np.array(coords), residue_nums


def identify_domains_from_pae(pae_matrix: np.ndarray, threshold: float = 5.0) -> List[Tuple[int, int]]:
    """
    Identify potential domains from a PAE matrix.

    Domains appear as low-PAE blocks along the diagonal.

    Parameters
    ----------
    pae_matrix : numpy.ndarray
        2D PAE matrix
    threshold : float
        PAE threshold for domain definition (default: 5 Å)

    Returns
    -------
    list
        List of (start, end) tuples for each identified domain

    Examples
    --------
    >>> domains = identify_domains_from_pae(pae_matrix)
    >>> for i, (start, end) in enumerate(domains):
    ...     print(f"Domain {i+1}: residues {start}-{end}")

    Notes
    -----
    This is a simple heuristic method. For rigorous domain analysis,
    consider using specialized tools like CATH or SCOP.
    """
    n = pae_matrix.shape[0]

    # Find blocks of low PAE
    # Simple approach: look for contiguous regions below threshold
    in_domain = pae_matrix < threshold

    domains = []
    current_start = None

    for i in range(n):
        # Check if this residue has low PAE with nearby residues
        window_start = max(0, i - 5)
        window_end = min(n, i + 5)
        local_pae = pae_matrix[i, window_start:window_end].mean()

        if local_pae < threshold:
            if current_start is None:
                current_start = i
        else:
            if current_start is not None:
                # End of domain
                if i - current_start >= 20:  # Minimum domain size
                    domains.append((current_start, i - 1))
                current_start = None

    # Don't forget the last domain
    if current_start is not None and n - current_start >= 20:
        domains.append((current_start, n - 1))

    return domains


def get_plddt_category(score: float) -> str:
    """
    Convert a pLDDT score to its confidence category.

    Parameters
    ----------
    score : float
        pLDDT score (0-100)

    Returns
    -------
    str
        Category name: 'very_high', 'confident', 'low', or 'very_low'
    """
    if score > 90:
        return 'very_high'
    elif score > 70:
        return 'confident'
    elif score > 50:
        return 'low'
    else:
        return 'very_low'


def summarize_structure(pdb_text: str) -> Dict:
    """
    Generate a summary of a protein structure.

    Parameters
    ----------
    pdb_text : str
        Contents of a PDB file

    Returns
    -------
    dict
        Summary statistics about the structure

    Examples
    --------
    >>> summary = summarize_structure(pdb_text)
    >>> print(f"Chains: {summary['num_chains']}")
    >>> print(f"Residues: {summary['num_residues']}")
    """
    structure = parse_pdb(pdb_text)
    plddt_scores = extract_plddt_scores(pdb_text)

    # Flatten pLDDT scores
    all_plddt = []
    for chain_scores in plddt_scores.values():
        all_plddt.extend(chain_scores)

    summary = {
        'num_chains': len(structure['chains']),
        'chains': structure['chains'],
        'num_residues': len(structure['residues']),
        'num_atoms': len(structure['atoms']),
        'header': structure['header'],
    }

    if all_plddt:
        summary['mean_plddt'] = np.mean(all_plddt)
        summary['min_plddt'] = np.min(all_plddt)
        summary['max_plddt'] = np.max(all_plddt)

        # Count residues in each confidence category
        categories = {'very_high': 0, 'confident': 0, 'low': 0, 'very_low': 0}
        for score in all_plddt:
            categories[get_plddt_category(score)] += 1
        summary['plddt_categories'] = categories

    return summary
