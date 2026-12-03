"""Summarize Minimac HDS per ancestry, all arrays and eligible reference arrays."""
import csv
import gzip
import sys

import numpy as np


def write_stats(vcf, group_file, manifest, output):
    with open(group_file) as f:
        groups = {iid: labels.split(",") for iid, labels in csv.reader(f, delimiter="\t")}
    with open(manifest) as f:
        populations = list(csv.DictReader(f, delimiter="\t"))
    with gzip.open(vcf, "rt") as source, gzip.open(output, "wt") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "ref", "alt", "population", "ancestry_group",
                         "n_arrays", "n_haplotypes", "af_hds", "r2_hds", "af_minimac", "r2_minimac"))
        for line in source:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                if set(samples) != groups.keys() or len(samples) != len(groups):
                    raise ValueError("Minimac sample set differs from phasing population")
                subsets = [(p, [i for i, s in enumerate(samples) if p["population"] in groups[s]])
                           for p in populations]
                continue
            fields = line.rstrip().split("\t")
            idx = fields[8].split(":").index("HDS")
            info = dict(x.split("=", 1) for x in fields[7].split(";") if "=" in x)
            pairs = [s.split(":")[idx] for s in fields[9:]]
            numeric = ",".join("nan,nan" if pair == "." else pair for pair in pairs)
            if "." in pairs or any(pair.startswith(".,") or pair.endswith(",.") for pair in pairs):
                numeric = ",".join("nan" if token == "." else token for token in numeric.split(","))
            h = np.fromstring(numeric, sep=",")
            if len(h) != 2 * len(samples):
                raise ValueError("Expected two autosomal haplotype dosages per array")
            h = h.reshape(-1, 2)
            for p, cols in subsets:
                v = h[cols].ravel()
                v = v[np.isfinite(v)]
                af = float(v.mean()) if len(v) else None
                r2 = float(v.var()) / (af * (1 - af)) if af is not None and 0 < af < 1 else ""
                native = p["population"] == "ALL"
                writer.writerow((fields[0], fields[1], fields[3], fields[4], p["population"],
                                 p["ancestry_group"], len(cols), len(v), af if af is not None else "",
                                 r2, info.get("AF", "") if native else "", info.get("R2", "") if native else ""))


if __name__ == "__main__":
    write_stats(snakemake.input.vcf, snakemake.input.groups, snakemake.input.manifest, snakemake.output[0])
