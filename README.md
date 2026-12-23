# Phylogenetic Reconstruction

An automated workflow for reconstructing phylogenetic trees from small subunit (18S) ribosomal RNA sequences.

I developed this project to explore the mathematical and computational methods underlying phylogenetic inference. Having initially used FastTree for tree construction, I replaced this stage with a Python implementation of distance-based phylogenetic reconstruction to investigate how evolutionary distances are estimated and used to infer tree topology.

## Workflow

1. **Sequence retrieval** – Download reference sequences from NCBI using accession numbers specified in `design.csv`.
2. **Multiple sequence alignment** – Align sequences using MAFFT.
3. **Distance estimation** – Calculate pairwise nucleotide distances and apply the Jukes–Cantor correction.
4. **Tree reconstruction** – Implement the neighbour-joining algorithm in Python and export the resulting tree in Newick format.
5. **Visualisation** – Render the tree using Newick Utilities and ImageMagick.

The workflow is automated using GNU Make.

## Methods

### Evolutionary distance estimation

For each pair of aligned sequences, the proportion of differing nucleotides (p-distance) is calculated, excluding positions containing gaps or ambiguous nucleotides in either sequence.

The Jukes–Cantor correction accounts for the possibility of multiple substitutions occurring at the same site.

$$
d = -\frac{3}{4}\ln\left(1-\frac{4p}{3}\right)
$$

The resulting evolutionary distances are stored in a symmetric distance matrix.

### Neighbour-joining

The neighbour-joining algorithm iteratively identifies and joins pairs of nodes using the Q-matrix criterion:

$$
Q(i,j) = (n-2)d(i,j) - \sum_k d(i,k) - \sum_k d(j,k)
$$

At each iteration, branch lengths are estimated and the distance matrix is updated until three nodes remain, producing an unrooted phylogenetic tree.

Both distance estimation and neighbour-joining are implemented using the Python standard library.

## Results

The example dataset contains five species spanning a range of evolutionary distances.

| Species | Common name | NCBI accession |
|---|---|---|
| *Homo sapiens* | Human | NR_003286.4 |
| *Pan troglodytes* | Chimpanzee | XR_008543596.2 |
| *Mus musculus* | Mouse | NR_003278.3 |
| *Danio rerio* | Zebrafish | XR_012407111.1 |
| *Anopheles gambiae* | Mosquito | AM157179.1 |

![Reconstructed phylogenetic tree](tree.png)

The reconstructed topology is consistent with the expected evolutionary relationships between the five species. Human and chimpanzee sequences exhibit the smallest pairwise evolutionary distance, differing at just three of 1,869 comparable nucleotide positions.

Branch lengths represent estimated substitutions per site.

## Limitations

- The Jukes–Cantor model assumes equal nucleotide frequencies and substitution rates.
- Pairwise deletion means that different sequence pairs may be compared across different sets of alignment positions.
- A single conserved gene provides limited information for resolving closely related species.
- Branch support has not been assessed through bootstrapping.

## Reproducing the analysis

### Dependencies

- Python 3
- GNU Make
- NCBI EDirect
- MAFFT
- Newick Utilities
- ImageMagick

### Run the complete workflow

```bash
make clean
make
```

### Use scientific names instead of common names

```bash
make clean
make LABEL=species_name
```

### Run tree reconstruction independently

The supplied alignment allows the Python implementation to be run without installing any external bioinformatics tools.

```bash
python3 build_tree.py aligned.fasta > tree.nwk
```

The evolutionary distance matrix is printed to standard error and the Newick tree to standard output.

## Repository contents

| File | Description |
|---|---|
| `Makefile` | Workflow automation |
| `design.csv` | Species names and NCBI accession numbers |
| `sequences.fasta` | Unaligned nucleotide sequences |
| `aligned.fasta` | MAFFT multiple sequence alignment |
| `build_tree.py` | Evolutionary distance estimation and neighbour-joining |
| `tree.nwk` | Reconstructed tree in Newick format |
| `tree.png` | Tree visualisation |
