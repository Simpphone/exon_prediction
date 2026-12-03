"""Split prepared chromosome 9 windows into three contiguous regions."""
import csv
from pathlib import Path

import numpy as np


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def split_dataset(project, output):
    processed = project / "data" / "processed"
    dataset = processed / "exon_python"
    windows = read_rows(dataset / "chr9_windows.tsv")
    labels = np.load(dataset / "chr9_labels.npy", mmap_mode="r")
    inputs = np.load(dataset / "chr9_onehot.npy", mmap_mode="r")
    if labels.ndim != 2 or labels.shape[0] != len(windows):
        raise ValueError("Labels and window manifest do not align.")
    if inputs.shape != (*labels.shape, 4):
        raise ValueError("One-hot and label shapes do not align.")

    last = 0
    for index, row in enumerate(windows):
        start, end, valid = (int(row[key]) for key in ("start", "end", "valid_bases"))
        if (int(row["window_index"]) != index or row["chromosome"] != "9"
                or start != last + 1 or end - start + 1 != valid
                or not 1 <= valid <= labels.shape[1]):
            raise ValueError(f"Invalid window: {row}")
        last = end

    # Keep every annotated gene span wholly on one side of each boundary.
    spans = {}
    for row in read_rows(processed / "chr9_exons.tsv"):
        gene = row["gene_id"]
        start, end = int(row["start"]), int(row["end"])
        old_start, old_end = spans.get(gene, (start, end))
        spans[gene] = min(start, old_start), max(end, old_end)

    safe = [
        i for i in range(1, len(windows))
        if not any(start <= int(windows[i - 1]["end"]) < end
                   for start, end in spans.values())
    ]
    if len(safe) < 2:
        raise ValueError("Fewer than two boundaries outside annotated gene spans.")
    first = min(safe[:-1], key=lambda i: abs(i - 0.8 * len(windows)))
    second = min((i for i in safe if i > first), key=lambda i: abs(i - 0.9 * len(windows)))

    result = []
    for name, begin, stop in (
        ("train", 0, first), ("validation", first, second), ("test", second, len(windows))
    ):
        valid_bases, positives = 0, 0
        for index in range(begin, stop):
            row = windows[index]
            valid = int(row["valid_bases"])
            target = labels[index, :valid]
            if target.max() > 1:
                raise ValueError(f"Invalid label in window {index}")
            count = int(target.sum())
            result.append({**row, "split": name, "exon_bases": count})
            valid_bases += valid
            positives += count
        if not 0 < positives < valid_bases:
            raise ValueError(f"{name} is missing a label class.")
        print(f"{name}: {stop-begin} windows | {windows[begin]['start']}-"
              f"{windows[stop-1]['end']} | {valid_bases} valid | "
              f"{positives} exon | {positives/valid_bases:.2%}")

    with output.open("x", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(result[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(result)
    print(f"Saved to: {output.resolve()}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path, nargs="?")
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    project = args.project
    if project is None:
        project = Path(input("Please enter your project folder path: ").strip().strip('"'))
    output = args.output or project / "data" / "processed" / "chr9_splits.tsv"
    split_dataset(project, output)
