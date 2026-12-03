# exon_prediction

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
