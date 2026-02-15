"""
Sequence Utilities

Functions for fetching, parsing, and validating protein sequences.
Designed for educational use with clear documentation.
"""

import re
import requests
from typing import Dict, List, Optional, Tuple


# The 20 standard amino acids with their properties
AMINO_ACIDS = {
    'A': {'name': 'Alanine', 'three_letter': 'Ala', 'category': 'nonpolar', 'charge': 'neutral'},
    'C': {'name': 'Cysteine', 'three_letter': 'Cys', 'category': 'polar', 'charge': 'neutral'},
    'D': {'name': 'Aspartic acid', 'three_letter': 'Asp', 'category': 'polar', 'charge': 'negative'},
    'E': {'name': 'Glutamic acid', 'three_letter': 'Glu', 'category': 'polar', 'charge': 'negative'},
    'F': {'name': 'Phenylalanine', 'three_letter': 'Phe', 'category': 'nonpolar', 'charge': 'neutral'},
    'G': {'name': 'Glycine', 'three_letter': 'Gly', 'category': 'nonpolar', 'charge': 'neutral'},
    'H': {'name': 'Histidine', 'three_letter': 'His', 'category': 'polar', 'charge': 'positive'},
    'I': {'name': 'Isoleucine', 'three_letter': 'Ile', 'category': 'nonpolar', 'charge': 'neutral'},
    'K': {'name': 'Lysine', 'three_letter': 'Lys', 'category': 'polar', 'charge': 'positive'},
    'L': {'name': 'Leucine', 'three_letter': 'Leu', 'category': 'nonpolar', 'charge': 'neutral'},
    'M': {'name': 'Methionine', 'three_letter': 'Met', 'category': 'nonpolar', 'charge': 'neutral'},
    'N': {'name': 'Asparagine', 'three_letter': 'Asn', 'category': 'polar', 'charge': 'neutral'},
    'P': {'name': 'Proline', 'three_letter': 'Pro', 'category': 'nonpolar', 'charge': 'neutral'},
    'Q': {'name': 'Glutamine', 'three_letter': 'Gln', 'category': 'polar', 'charge': 'neutral'},
    'R': {'name': 'Arginine', 'three_letter': 'Arg', 'category': 'polar', 'charge': 'positive'},
    'S': {'name': 'Serine', 'three_letter': 'Ser', 'category': 'polar', 'charge': 'neutral'},
    'T': {'name': 'Threonine', 'three_letter': 'Thr', 'category': 'polar', 'charge': 'neutral'},
    'V': {'name': 'Valine', 'three_letter': 'Val', 'category': 'nonpolar', 'charge': 'neutral'},
    'W': {'name': 'Tryptophan', 'three_letter': 'Trp', 'category': 'nonpolar', 'charge': 'neutral'},
    'Y': {'name': 'Tyrosine', 'three_letter': 'Tyr', 'category': 'polar', 'charge': 'neutral'},
}

# Three-letter to one-letter mapping
THREE_TO_ONE = {v['three_letter'].upper(): k for k, v in AMINO_ACIDS.items()}


def fetch_uniprot_sequence(uniprot_id: str) -> Dict[str, str]:
    """
    Fetch a protein sequence from UniProt.

    Parameters
    ----------
    uniprot_id : str
        The UniProt accession ID (e.g., 'P00533' for EGFR)

    Returns
    -------
    dict
        Dictionary with 'id', 'name', 'sequence', and 'organism' keys

    Examples
    --------
    >>> result = fetch_uniprot_sequence('P00533')
    >>> print(result['name'])
    'Epidermal growth factor receptor'
    >>> print(len(result['sequence']))
    1210

    Notes
    -----
    This function uses the UniProt REST API. Make sure you have
    an internet connection.
    """
    # Clean up the ID
    uniprot_id = uniprot_id.strip().upper()

    # Fetch from UniProt
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    response = requests.get(url)

    if response.status_code == 404:
        raise ValueError(f"UniProt ID '{uniprot_id}' not found")
    response.raise_for_status()

    # Parse the FASTA response
    fasta_text = response.text
    result = parse_fasta(fasta_text)

    if not result:
        raise ValueError(f"Could not parse response for '{uniprot_id}'")

    return result[0]


def parse_fasta(fasta_text: str) -> List[Dict[str, str]]:
    """
    Parse FASTA format text into a list of sequences.

    FASTA format looks like this:
    >sp|P00533|EGFR_HUMAN Epidermal growth factor receptor OS=Homo sapiens
    MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEV
    VLGNLEITYVQRNYDLSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYENSYALA

    Parameters
    ----------
    fasta_text : str
        Text in FASTA format (can contain multiple sequences)

    Returns
    -------
    list
        List of dictionaries, each with 'id', 'header', and 'sequence' keys

    Examples
    --------
    >>> fasta = ">protein1\\nMKTAYIAK\\n>protein2\\nMGKTVDR"
    >>> sequences = parse_fasta(fasta)
    >>> len(sequences)
    2
    """
    sequences = []
    current_header = None
    current_sequence = []

    for line in fasta_text.strip().split('\n'):
        line = line.strip()

        if line.startswith('>'):
            # Save previous sequence if exists
            if current_header is not None:
                sequences.append({
                    'id': _extract_id_from_header(current_header),
                    'header': current_header,
                    'sequence': ''.join(current_sequence)
                })

            # Start new sequence
            current_header = line[1:]  # Remove '>'
            current_sequence = []
        else:
            # Add to current sequence
            current_sequence.append(line.upper())

    # Don't forget the last sequence
    if current_header is not None:
        sequences.append({
            'id': _extract_id_from_header(current_header),
            'header': current_header,
            'sequence': ''.join(current_sequence)
        })

    return sequences


def _extract_id_from_header(header: str) -> str:
    """Extract the ID from a FASTA header."""
    # Handle UniProt format: sp|P00533|EGFR_HUMAN
    if '|' in header:
        parts = header.split('|')
        if len(parts) >= 2:
            return parts[1]

    # Handle simple format: just take first word
    return header.split()[0]


def validate_sequence(sequence: str, allow_ambiguous: bool = False) -> Tuple[bool, str]:
    """
    Check if a sequence contains only valid amino acid characters.

    Parameters
    ----------
    sequence : str
        The amino acid sequence to validate
    allow_ambiguous : bool
        If True, allow ambiguous codes (B, J, X, Z)

    Returns
    -------
    tuple
        (is_valid, message) - is_valid is True if sequence is valid,
        message explains any issues found

    Examples
    --------
    >>> validate_sequence("MKTAYIAKQRQISFV")
    (True, 'Valid sequence of 15 amino acids')

    >>> validate_sequence("MKTAY123")
    (False, "Invalid characters found: ['1', '2', '3']")
    """
    # Clean the sequence
    sequence = sequence.upper().replace(' ', '').replace('\n', '')

    # Define valid characters
    valid_chars = set(AMINO_ACIDS.keys())
    if allow_ambiguous:
        valid_chars.update(['B', 'J', 'X', 'Z'])

    # Find invalid characters
    invalid_chars = [c for c in sequence if c not in valid_chars]

    if invalid_chars:
        unique_invalid = sorted(set(invalid_chars))
        return False, f"Invalid characters found: {unique_invalid}"

    if len(sequence) == 0:
        return False, "Sequence is empty"

    return True, f"Valid sequence of {len(sequence)} amino acids"


def get_amino_acid_properties(one_letter_code: str) -> Dict:
    """
    Get properties of an amino acid.

    Parameters
    ----------
    one_letter_code : str
        Single letter amino acid code (e.g., 'A' for Alanine)

    Returns
    -------
    dict
        Dictionary with name, three_letter, category, and charge

    Examples
    --------
    >>> props = get_amino_acid_properties('K')
    >>> print(props['name'])
    'Lysine'
    >>> print(props['charge'])
    'positive'
    """
    code = one_letter_code.upper()
    if code not in AMINO_ACIDS:
        raise ValueError(f"Unknown amino acid code: {one_letter_code}")
    return AMINO_ACIDS[code].copy()


def sequence_to_one_letter(sequence: str) -> str:
    """
    Convert three-letter amino acid codes to one-letter codes.

    Parameters
    ----------
    sequence : str
        Sequence with three-letter codes (e.g., 'AlaGlyLys' or 'Ala-Gly-Lys')

    Returns
    -------
    str
        One-letter sequence (e.g., 'AGK')

    Examples
    --------
    >>> sequence_to_one_letter('AlaGlyLys')
    'AGK'
    >>> sequence_to_one_letter('Ala-Gly-Lys')
    'AGK'
    """
    # Remove common separators
    cleaned = sequence.replace('-', '').replace(' ', '')

    # Find all three-letter codes
    result = []
    i = 0
    while i < len(cleaned):
        three_letter = cleaned[i:i+3].upper()
        if three_letter in THREE_TO_ONE:
            result.append(THREE_TO_ONE[three_letter])
            i += 3
        else:
            # Maybe it's already one-letter?
            if cleaned[i].upper() in AMINO_ACIDS:
                result.append(cleaned[i].upper())
                i += 1
            else:
                raise ValueError(f"Unknown amino acid code at position {i}: {cleaned[i:i+3]}")

    return ''.join(result)


def sequence_to_three_letter(sequence: str, separator: str = '') -> str:
    """
    Convert one-letter amino acid codes to three-letter codes.

    Parameters
    ----------
    sequence : str
        One-letter sequence (e.g., 'AGK')
    separator : str
        Character to put between amino acids (default: none)

    Returns
    -------
    str
        Three-letter sequence

    Examples
    --------
    >>> sequence_to_three_letter('AGK')
    'AlaGlyLys'
    >>> sequence_to_three_letter('AGK', separator='-')
    'Ala-Gly-Lys'
    """
    result = []
    for aa in sequence.upper():
        if aa in AMINO_ACIDS:
            result.append(AMINO_ACIDS[aa]['three_letter'])
        else:
            raise ValueError(f"Unknown amino acid: {aa}")

    return separator.join(result)


def calculate_sequence_stats(sequence: str) -> Dict:
    """
    Calculate statistics about a protein sequence.

    Parameters
    ----------
    sequence : str
        Amino acid sequence

    Returns
    -------
    dict
        Dictionary with various sequence statistics

    Examples
    --------
    >>> stats = calculate_sequence_stats('MKTAYIAKQRQISFV')
    >>> print(stats['length'])
    15
    >>> print(stats['composition']['M'])
    1
    """
    sequence = sequence.upper()

    # Count amino acids
    composition = {aa: 0 for aa in AMINO_ACIDS.keys()}
    for aa in sequence:
        if aa in composition:
            composition[aa] += 1

    # Calculate category percentages
    nonpolar = sum(composition[aa] for aa in AMINO_ACIDS if AMINO_ACIDS[aa]['category'] == 'nonpolar')
    polar = sum(composition[aa] for aa in AMINO_ACIDS if AMINO_ACIDS[aa]['category'] == 'polar')
    positive = sum(composition[aa] for aa in AMINO_ACIDS if AMINO_ACIDS[aa]['charge'] == 'positive')
    negative = sum(composition[aa] for aa in AMINO_ACIDS if AMINO_ACIDS[aa]['charge'] == 'negative')

    length = len(sequence)

    return {
        'length': length,
        'composition': composition,
        'nonpolar_percent': (nonpolar / length * 100) if length > 0 else 0,
        'polar_percent': (polar / length * 100) if length > 0 else 0,
        'positive_percent': (positive / length * 100) if length > 0 else 0,
        'negative_percent': (negative / length * 100) if length > 0 else 0,
        'net_charge': positive - negative,
    }


def write_fasta(sequences: List[Dict], filepath: str) -> None:
    """
    Write sequences to a FASTA file.

    Parameters
    ----------
    sequences : list
        List of dicts with 'id' and 'sequence' keys (and optional 'header')
    filepath : str
        Path to output file

    Examples
    --------
    >>> seqs = [{'id': 'protein1', 'sequence': 'MKTAYIAKQRQISFV'}]
    >>> write_fasta(seqs, 'output.fasta')
    """
    with open(filepath, 'w') as f:
        for seq in sequences:
            header = seq.get('header', seq['id'])
            f.write(f">{header}\n")

            # Write sequence in lines of 60 characters
            sequence = seq['sequence']
            for i in range(0, len(sequence), 60):
                f.write(sequence[i:i+60] + '\n')
