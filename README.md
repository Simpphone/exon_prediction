## exon_prediction

Project for human exon prediction.

- `data/raw/` holds reference sequences and exon annotations.
- `notebooks/` holds exploratory notebooks.
- `src/` holds source code.
- `models/` holds model artifacts.
- `results/` holds analysis outputs.

## Input data

Download these two human GRCh38 files from Ensembl release 112. Create `data/raw/` in the project folder and save both files there with their original names. The scripts read the `.gz` files directly.

- Chromosome 9 reference sequence (FASTA): [Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz](https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz)
- Gene annotations (GTF), from which the script selects chromosome 9 exons: [Homo_sapiens.GRCh38.112.chr.gtf.gz](https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.chr.gtf.gz)

## Python dependency

Install NumPy in the Python environment you use to run `src/prepare_chr9.py` and `src/split_chr9.py`.

```shell
python -m pip install numpy
```

## 1. Generate the Chromosome 9 Exon Table
Place these two original files in data/raw/, keeping their original filenames:
- Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz (the GRCh38 chromosome 9 sequence)
- Homo_sapiens.GRCh38.112.chr.gtf.gz (the Ensembl 112 GRCh38 annotation)
Open PowerShell in the root directory of the exon_prediction project and run:

src/extract_chr9_exons.ps1

The script generates data/processed/chr9_exons.tsv and displays the number of exon rows checked and one example sequence in the window. GTF coordinates are 1-based and include both the start and end positions. The example sequence is shown in the reference orientation from the FASTA file.

If the output file already exists, the script will stop. To regenerate it, rename the old table first to keep a copy.

## 2. Per-base labeling and sequence preprocessing for chromosome 9

This step uses src/prepare_chr9.py to generate a label for every base on chromosome 9 of GRCh38 based on exon coordinates. Positions that fall within any annotated exon are labeled 1 while all other positions are labeled 0. The script splits the DNA sequence and labels into non-overlapping 100 kbp segments at the same positions and one-hot encodes the DNA in the order A, C, G, T. Uncertain bases such as N are encoded as [0, 0, 0, 0].

Inputs and execution
Python and NumPy are required. Before running the script, place the following two files in the corresponding project locations:
- data/raw/Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz: the reference DNA sequence for chromosome 9.
- data/processed/chr9_exons.tsv: the chromosome 9 exon coordinate table extracted from the Ensembl 112 GTF in the previous step.
Open and run src/prepare_chr9.py in Spyder. When prompted, enter the path to the project root directory, which is the folder containing data and src. The results are saved to data/processed/exon_python/. If this directory already exists, the script stops to protect existing results.
Output files
File	Contents
chr9_onehot.npy	One-hot-encoded DNA, with shape (1384, 100000, 4).
chr9_labels.npy	        Position-aligned 0/1 labels, with shape (1384, 100000).
chr9_windows.tsv	Segment ID, chromosome ID, start and end coordinates, and the number of valid bases (valid_bases).A total of 138,394,717 bases were processed, producing 1,384 segments. The final segment contains 94,717 valid bases and is padded with 5,283 positions. During training and evaluation, padded positions should be excluded based on valid_bases.
