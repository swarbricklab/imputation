"""Recount allele frequency and calculate haplotype-dosage R2 by population.

Read batches of VCF records. Numeric reductions run over contiguous arrays in
NumPy. The annotation table has one row per ordered VCF allele. AC_REF/AN_REF
are hard-call ALT/called allele counts over the selected unrelated arrays.
R2 uses the population variance of the available haplotype dosages.

The table keeps every column. The header lists only the tags written to the
VCF's INFO: the group R2 tags are left out, because scored against WGS on
arrays outside their own calculation they ranked errors worse than Minimac's
R2 in every group, and the cohort tags repeat Minimac's R2 and AF.
"""
import csv
import gzip
import io
import itertools
import json
import math
import multiprocessing
import re

import numpy as np

from qc_io import deterministic_text_gzip


def tag_suffix(label):
    if label == "COHORT" or label.startswith("GROUP_") or not re.fullmatch(r"[A-Za-z0-9_]+", label):
        return "GROUP_" + label.encode("utf-8").hex()
    return label


def stats(values, minimum_arrays):
    available = np.isfinite(values)
    n = available.sum(axis=(1, 2))
    total = np.nansum(values, axis=(1, 2))
    with np.errstate(divide="ignore", invalid="ignore"):
        af = total / n
        variance = np.nansum(values * values, axis=(1, 2)) / n - af * af
        r2 = variance / (af * (1 - af))
    full_arrays = available.all(axis=2).sum(axis=1)
    r2[(full_arrays < minimum_arrays) | (af <= 0) | (af >= 1)] = np.nan
    return n, af, np.clip(r2, 0, 1)


def cell_fields(record, n_samples):
    fields = record.rstrip().split("\t")
    if len(fields) != n_samples + 9:
        raise ValueError("Minimac sample field count does not match the VCF header")
    fmt = fields[8].split(":")
    gt, hds = fmt.index("GT"), fmt.index("HDS")
    calls, dosages = [], []
    for cell in fields[9:]:
        v = cell.split(":")
        calls.append(v[gt])
        h = v[hds]
        dosages.append("nan,nan" if h == "." else h)
    tokens = ",".join(dosages)
    tokens = re.sub(r"(?<![^,])\.(?![^,])", "nan", tokens) if ",.," in tokens or tokens.startswith(".,") or tokens.endswith(",.") else tokens
    return fields[:2] + fields[3:5], calls, tokens


def write_stats(vcf, group_file, manifest, output, header, minimum_arrays, model_samples=None, workers=1):
    with open(group_file) as f:
        groups = {iid: labels.split(",") for iid, labels in csv.reader(f, delimiter="\t")}
    if model_samples is not None:
        with open(model_samples) as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if {r["plink_iid"] for r in rows} != groups.keys():
            raise ValueError("Heterozygosity sample table differs from phasing population")
        groups = {r["plink_iid"]: groups[r["plink_iid"]] for r in rows if r["enters_model"] == "true"}
    with open(manifest) as f:
        populations = list(csv.DictReader(f, delimiter="\t"))
    with gzip.open(vcf, "rt") as source, deterministic_text_gzip(output) as target, open(header, "w") as hdr:
        for line in source:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                break
        else:
            raise ValueError("No Minimac sample header")
        if set(samples) != groups.keys() or len(samples) != len(groups):
            raise ValueError("Minimac sample set differs from phasing population")
        ref_cols = [i for i, iid in enumerate(samples) if "REFERENCE" in groups[iid]]
        subsets = {}
        columns = ["#CHROM", "POS", "REF", "ALT"]
        def tag(name, typ, description, in_vcf=True):
            columns.append(name)
            if in_vcf:
                    print(f'##INFO=<ID={name},Number=1,Type={typ},Description={json.dumps(description)}>', file=hdr)
        tag("AC_REF", "Integer", "ALT alleles in the delivered GT of unrelated reference arrays; where GT is imputed these are the model's calls, not the probe's")
        tag("AN_REF", "Integer", "Called alleles in the delivered GT of unrelated reference arrays; where GT is imputed these are the model's calls, not the probe's")
        tag("AF_REF", "Float", "AC_REF/AN_REF: ALT frequency in the delivered GT of unrelated reference arrays; where GT is imputed it follows the model's calls, not the probe's")
        for p in populations:
            label, token = p["ancestry_group"], p["population"]
            if token != "ALL" and (not label or token.endswith("_ARRAYS")):
                continue
            name = "COHORT" if token == "ALL" else tag_suffix(label)
            if not re.fullmatch(r"[A-Za-z0-9_]+", name) or name in subsets:
                raise ValueError(f"Cannot form a unique VCF population tag for {name!r}")
            cols = [i for i, iid in enumerate(samples) if token in groups[iid]]
            subsets[name] = cols
            population = "all arrays" if token == "ALL" else f"unrelated reference arrays of ancestry {label}"
            suffix = f"among {len(cols)} {population}"
            tag("NH_" + name, "Integer", "Number of callable haplotype dosages " + suffix, name != "COHORT")
            tag("AF_HDS_" + name, "Float", "Mean haplotype dosage " + suffix, name != "COHORT")
            tag("R2_" + name, "Float", f"Variance of HDS divided by p(1-p) {suffix}. Requires at least {minimum_arrays} complete arrays", False)
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        batches = iter(lambda: list(itertools.islice(source, 256)), [])
        setup = (len(samples), ref_cols, list(subsets.values()), minimum_arrays)
        if workers > 1:
            # imap returns the workers' rows in input order, so the table does not
            # depend on the number of workers.
            with multiprocessing.get_context("fork").Pool(workers, set_batch, setup) as pool:
                for rows in pool.imap(batch_rows, batches):
                    target.write(rows)
        else:
            set_batch(*setup)
            for rows in map(batch_rows, batches):
                target.write(rows)


def set_batch(n_samples, ref_cols, subsets, minimum_arrays):
    global batch
    batch = n_samples, ref_cols, subsets, minimum_arrays


def batch_rows(records):
    n_samples, ref_cols, subsets, minimum_arrays = batch
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    parsed = [cell_fields(line, n_samples) for line in records]
    flat = np.fromstring(",".join(r[2] for r in parsed), sep=",")
    if len(flat) != len(parsed) * n_samples * 2:
        raise ValueError("Expected two numeric HDS fields per autosomal genotype")
    matrix = flat.reshape(len(parsed), n_samples, 2)
    vectors = []
    for cols in subsets:
        vectors.extend(stats(matrix[:, cols, :], minimum_arrays))
    for k, (key, calls, _) in enumerate(parsed):
        alleles = [a for i in ref_cols for a in calls[i].replace("|", "/").split("/") if a != "."]
        if not set(alleles) <= {"0", "1"}:
            raise ValueError("Expected biallelic GT in Minimac output")
        ac, an = alleles.count("1"), len(alleles)
        values = [v[k] for v in vectors]
        writer.writerow(key + [ac, an, f"{ac / an:.7g}" if an else "."] +
                        [f"{v:.7g}" if math.isfinite(v) else "." for v in values])
    return text.getvalue()


if __name__ == "__main__":
    write_stats(snakemake.input.vcf, snakemake.input.groups, snakemake.input.manifest,
                snakemake.output.tsv, snakemake.output.header, snakemake.params.minimum, snakemake.input.model_samples,
                int(snakemake.resources.threads))
