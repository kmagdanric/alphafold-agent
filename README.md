# AlphaFold Educational Curriculum

A beginner-friendly educational curriculum for learning protein structure prediction with AlphaFold and ColabFold. No biology background required!

## What You'll Learn

- **Protein Basics**: What proteins are, how they're structured, and why structure matters
- **Running Predictions**: How to use ColabFold to predict protein structures
- **Interpreting Results**: Understanding confidence scores, limitations, and validation
- **Visualization**: Creating beautiful 3D visualizations of protein structures
- **Real-World Applications**: Drug design, disease mutations, and case studies

## Prerequisites

- Basic Python programming knowledge
- A Google account (for running notebooks on Colab)
- Curiosity about biology and proteins!

**No biology background needed** - we explain everything from scratch.

## Learning Path

### Module 01: Fundamentals
Start here if you're new to proteins and biology.

| Notebook | Description |
|----------|-------------|
| [01_what_are_proteins](01_fundamentals/01_what_are_proteins.ipynb) | Amino acids, protein synthesis, building blocks |
| [02_protein_structure_levels](01_fundamentals/02_protein_structure_levels.ipynb) | Primary, secondary, tertiary, quaternary structure |
| [03_why_structure_matters](01_fundamentals/03_why_structure_matters.ipynb) | Structure-function relationships, drug design |

### Module 02: Running Predictions
Learn how to predict protein structures yourself.

| Notebook | Description |
|----------|-------------|
| [01_getting_sequences](02_running_predictions/01_getting_sequences.ipynb) | UniProt, FASTA format, finding sequences |
| [02_colabfold_tutorial](02_running_predictions/02_colabfold_tutorial.ipynb) | Step-by-step ColabFold walkthrough |
| [03_batch_predictions](02_running_predictions/03_batch_predictions.ipynb) | Running multiple predictions efficiently |

### Module 03: Interpreting Results
Understand what your predictions mean (and their limitations).

| Notebook | Description |
|----------|-------------|
| [01_confidence_scores](03_interpreting_results/01_confidence_scores.ipynb) | pLDDT scores and what they mean |
| [02_pae_analysis](03_interpreting_results/02_pae_analysis.ipynb) | Predicted Aligned Error and domain analysis |
| [03_limitations_and_validation](03_interpreting_results/03_limitations_and_validation.ipynb) | When predictions fail and how to validate |

### Module 04: Visualization
Create stunning 3D visualizations of protein structures.

| Notebook | Description |
|----------|-------------|
| [01_py3dmol_basics](04_visualization/01_py3dmol_basics.ipynb) | Interactive 3D visualization in notebooks |
| [02_comparing_structures](04_visualization/02_comparing_structures.ipynb) | Structural alignment and comparison |

### Module 05: Downstream Analysis
Apply predictions to real research questions.

| Notebook | Description |
|----------|-------------|
| [01_binding_sites](05_downstream_analysis/01_binding_sites.ipynb) | Finding and analyzing binding pockets |
| [02_mutation_analysis](05_downstream_analysis/02_mutation_analysis.ipynb) | Predicting effects of mutations |

### Module 06: Case Studies
Complete real-world examples from start to finish.

| Notebook | Description |
|----------|-------------|
| [01_hemoglobin_sickle_cell](06_case_studies/01_hemoglobin_sickle_cell.ipynb) | Structural basis of sickle cell disease |
| [02_covid_spike_protein](06_case_studies/02_covid_spike_protein.ipynb) | Understanding SARS-CoV-2 spike variants |

### Module 07: AlphaFold 3
Learn about the latest AlphaFold model and its expanded capabilities.

| Notebook | Description |
|----------|-------------|
| [01_alphafold3_intro](07_alphafold3/01_alphafold3_intro.ipynb) | What's new in AF3, using the AlphaFold Server |

## Running the Notebooks

### Option 1: Google Colab (Recommended)
1. Click on any notebook link above
2. Click "Open in Colab" button
3. Run cells with Shift+Enter
4. Free GPU access for predictions!

### Option 2: Local Installation
```bash
# Clone the repository
git clone https://github.com/yourusername/alphafold-curriculum.git
cd alphafold-curriculum

# Create virtual environment
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt

# Launch Jupyter
jupyter notebook
```

## Example Data

The `data/` directory contains example protein sequences and instructions for downloading structures:

- `data/example_sequences/` - FASTA files for practice
- `data/example_structures/` - Instructions for downloading PDB files

## Design Philosophy

This curriculum follows these principles:

1. **Beginner-first**: Every concept is explained from scratch
2. **Visual learning**: Extensive use of diagrams and 3D visualizations
3. **Learn by doing**: Every notebook has runnable code exercises
4. **Healthy skepticism**: We always discuss limitations and edge cases
5. **Colab-compatible**: Everything runs on free Google Colab GPUs

## Contributing

Found a bug? Have a suggestion? Contributions are welcome!

1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Submit a pull request

## License

MIT License - feel free to use this for teaching and learning!

## Acknowledgments

- [AlphaFold](https://alphafold.ebi.ac.uk/) by DeepMind
- [ColabFold](https://github.com/sokrypton/ColabFold) by Sergey Ovchinnikov et al.
- The structural biology community for making science accessible

---

**Ready to start?** Begin with [Module 01: What Are Proteins](01_fundamentals/01_what_are_proteins.ipynb)!
