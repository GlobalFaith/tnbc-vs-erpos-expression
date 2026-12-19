#!/usr/bin/env python3
"""Prepare limma-voom inputs from a GEO counts matrix and series matrix.

Subsets the counts matrix to two sample groups and writes a matching
factor table. The factor table is written in the same order as the counts
columns, because limma assigns groups positionally: a mismatched order
compares the wrong samples and fails silently.

Usage:
    python3 prepare_inputs.py <counts.tsv> <series_matrix.txt> <outdir>
"""
import sys
import os
from collections import Counter

GROUPS = {
    "Triple Negative Breast Cancer Primary Tumor": "TNBC",
    "ER+ Breast Cancer Primary Tumor": "ERpos",
}


def read_series_matrix(path):
    """Return {sample_id: source_name} from a GEO series matrix."""
    fields = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            fields.setdefault(parts[0], []).append(
                [p.strip('"') for p in parts[1:]]
            )
    ids = fields["!Sample_geo_accession"][0]
    source = fields["!Sample_source_name_ch1"][0]
    return dict(zip(ids, source))


def main(counts_path, series_path, outdir):
    os.makedirs(outdir, exist_ok=True)
    group_of = read_series_matrix(series_path)

    with open(counts_path) as f:
        header = f.readline().rstrip("\n").split("\t")
    samples = header[1:]

    keep_idx, keep_names, keep_groups = [], [], []
    for i, s in enumerate(samples):
        label = GROUPS.get(group_of.get(s, ""))
        if label:
            keep_idx.append(i + 1)        # +1 skips the gene ID column
            keep_names.append(s)
            keep_groups.append(label)

    print(f"samples in counts matrix: {len(samples)}")
    print(f"samples kept: {len(keep_names)}  {dict(Counter(keep_groups))}")
    if not keep_names:
        sys.exit("No samples matched the requested groups.")

    counts_out = os.path.join(outdir, "counts_TNBC_vs_ERpos.tsv")
    with open(counts_path) as fin, open(counts_out, "w", newline="") as fout:
        first = fin.readline().rstrip("\n").split("\t")
        fout.write("\t".join([first[0]] + [first[i] for i in keep_idx]) + "\n")
        n = 0
        for line in fin:
            p = line.rstrip("\n").split("\t")
            fout.write("\t".join([p[0]] + [p[i] for i in keep_idx]) + "\n")
            n += 1
    print(f"wrote {counts_out}  ({n} genes)")

    factor_out = os.path.join(outdir, "factordata_TNBC_vs_ERpos.tsv")
    with open(factor_out, "w", newline="") as f:
        f.write("Sample\tGroup\n")
        for s, g in zip(keep_names, keep_groups):
            f.write(f"{s}\t{g}\n")
    print(f"wrote {factor_out}")

    # The check that matters: column order must equal factor row order.
    with open(counts_out) as f:
        cols = f.readline().rstrip("\n").split("\t")[1:]
    with open(factor_out) as f:
        rows = [l.split("\t")[0] for l in f.read().strip().split("\n")[1:]]
    assert cols == rows, "column order does not match factor table order"
    print(f"verified: {len(cols)} counts columns match {len(rows)} factor rows, in order")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
