# -*- coding: utf-8 -*-
"""
Created on Thu Dec  3 19:16:22 2026

@author: 18396
"""

import csv
import gzip
import re
from pathlib import Path

import numpy as np

WINDOW = 100_000
FASTA = "Homo_sapiens.GRCh38.dna.chromosome.9.fa.gz"


def read_sequence(path):
    with gzip.open(path, "rb") as fasta:
        header = fasta.readline()
        match = re.match(rb"^>9\s.*chromosome:GRCh38:9:1:(\d+):1(?:\s|$)", header)
        if not match:
            raise ValueError("Expected a GRCh38 chromosome 9 FASTA.")
        sequence = b"".join(fasta.read().split())
    if b">" in sequence or len(sequence) != int(match[1]):
        raise ValueError("Unexpected FASTA length or additional FASTA record.")
    return sequence


def write_dataset(project, output):
    sequence = read_sequence(project / "data" / "raw" / FASTA)
    length = len(sequence)

    # GTF coordinates start at 1 and include both ends.
    exon_labels = np.zeros(length, dtype=np.uint8)
    with (project / "data" / "processed" / "chr9_exons.tsv").open(
        encoding="utf-8", newline=""
    ) as table:
        for row in csv.DictReader(table, delimiter="\t"):
            start, end = int(row["start"]), int(row["end"])
            if row["chromosome"] != "9" or not 1 <= start <= end <= length:
                raise ValueError(f"Invalid exon coordinates: {row}")
            exon_labels[start - 1:end] = 1

    positives = int(exon_labels.sum())
    if positives == 0:
        raise ValueError("No annotated exon bases found.")

    # Channel order: A, C, G, T. Unknown characters map to all zeros.
    lookup = np.zeros((256, 4), dtype=np.uint8)
    for channel, base in enumerate("ACGT"):
        lookup[ord(base), channel] = lookup[ord(base.lower()), channel] = 1

    windows = (length + WINDOW - 1) // WINDOW
    output.mkdir(parents=True, exist_ok=False)
    inputs = np.lib.format.open_memmap(
        output / "chr9_onehot.npy", mode="w+", dtype=np.uint8,
        shape=(windows, WINDOW, 4),
    )
    labels = np.lib.format.open_memmap(
        output / "chr9_labels.npy", mode="w+", dtype=np.uint8,
        shape=(windows, WINDOW),
    )
    with (output / "chr9_windows.tsv").open("x", encoding="utf-8", newline="") as file:
        manifest = csv.writer(file, delimiter="\t")
        manifest.writerow(["window_index", "chromosome", "start", "end", "valid_bases"])
        for index, start in enumerate(range(0, length, WINDOW)):
            end = min(start + WINDOW, length)
            valid = end - start
            bases = np.frombuffer(sequence, dtype=np.uint8, count=valid, offset=start)
            inputs[index, :valid] = lookup[bases]
            labels[index, :valid] = exon_labels[start:end]
            inputs[index, valid:] = 0
            labels[index, valid:] = 0
            manifest.writerow([index, 9, start + 1, end, valid])
    inputs.flush()
    labels.flush()
    print(f"Bases: {length:,} | Label 1: {positives:,} | Label 0: {length - positives:,}")
    print(f"Windows: {windows:,} | Saved to: {output.resolve()}")


if __name__ == "__main__":
    address = input("Please enter path of your project folder \"/exon_prediction\": ").strip().strip('"')
    project = Path(address)
    output = project / "data" / "processed" / "exon_python"
    write_dataset(project, output)