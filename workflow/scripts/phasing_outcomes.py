"""Reconcile the records and sample names offered to Eagle with its output."""
import csv
import gzip
from pathlib import Path

from qc_io import deterministic_text_gzip, vcf_records


def per_chromosome(offered, phased, match, output, order, counts):
    offered_samples, input_rows = vcf_records(offered)
    phased_samples, phased_rows = vcf_records(phased)
    if len(set(phased_samples)) != len(phased_samples) or set(offered_samples) != set(phased_samples):
        raise ValueError("Phasing changed the sample set")
    def keyed(rows):
        return {(c, p, r, a) for c, p, _, r, a in rows}
    input_keys = keyed(input_rows)
    phased_keys = keyed(phased_rows)
    if len(input_keys) != len(input_rows) or len(phased_keys) != len(phased_rows):
        raise ValueError("Duplicate ordered allele in phasing input or output")
    read = exact = kept = 0
    with gzip.open(match, "rt") as stream, deterministic_text_gzip(output) as dest:
        reader = csv.DictReader(stream, delimiter="\t")
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(("probeset_id", "chrom", "pos", "ref", "alt", "allele_match", "phasing_outcome"))
        for row in reader:
            read += 1
            matched = row["decision"] == "exact"
            exact += int(matched)
            key = tuple(row[k] for k in ("chrom", "pos", "ref", "alt"))
            if not matched:
                outcome = "not_matched"
            elif key not in input_keys:
                outcome = "not_offered"
            elif key in phased_keys:
                outcome = "phased"
                kept += 1
            else:
                outcome = "removed_by_eagle"
            writer.writerow((row["probe"], *key, row["decision"], outcome))
    if len(input_keys & phased_keys) != kept:
        raise ValueError("Eagle output contains an unaccounted measured allele")
    Path(order).write_text("".join(iid + "\n" for iid in phased_samples))
    Path(counts).write_text("\t".join(map(str, (read, exact, len(input_keys), kept, len(phased_keys)))) + "\n")


def withheld_otv(selection):
    """Count records site selection withheld because genotyping recovered the probe by OTV recall."""
    with gzip.open(selection, "rt") as stream:
        return sum("otv_recalled" in row["decision"].split(",") for row in csv.DictReader(stream, delimiter="\t"))


def cohort(orders, counts, minimac, psam, mapping, sample_output, funnel, selection=None):
    order = Path(orders[0]).read_text().splitlines()
    if any(Path(p).read_text().splitlines() != order for p in orders[1:]):
        raise ValueError("Eagle chromosomes have inconsistent sample order")
    with open(mapping) as stream:
        raw = {iid: array for array, iid in csv.reader(stream, delimiter="\t")}
    with open(psam) as stream:
        anc = {r["IID"]: r["Provided_Ancestry"] for r in csv.DictReader(stream, delimiter="\t")}
    if not set(order) <= anc.keys() or not set(order) <= raw.keys():
        raise ValueError("Unexpected phased sample in PSAM/ID map")
    with open(sample_output, "w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("array_id","ancestry_group","phasing_column"))
        for array, group, col in sorted((raw[iid], anc[iid], i) for i, iid in enumerate(order, 1)):
            writer.writerow((array, group, col))
    totals = [sum(v) for v in zip(*(map(int, Path(p).read_text().split()) for p in counts))]
    read, exact, selected, kept, phased = totals
    otv = withheld_otv(selection) if selection else 0
    # The step appears only when a probe was withheld, so a producer VCF
    # without the flag gives the same funnel as before.
    withheld = [("withhold_otv_recalled", exact, exact - otv)] if otv else []
    rows = [("measured_allele_match", read, exact), *withheld, ("select_common_sites", exact - otv, selected),
            ("eagle_prephasing",selected,phased), ("minimac_imputation",phased,int(Path(minimac).read_text()))]
    with open(funnel, "w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("step","ancestry_group","step_order","n_sites_in","n_sites_out"))
        for step, num, before, after in sorted((s,i,b,a) for i,(s,b,a) in enumerate(rows,1)):
            writer.writerow((step, "all", num, before, after))


if __name__ == "__main__":
    if snakemake.params.mode == "chromosome":
        per_chromosome(snakemake.input.offered, snakemake.input.phased, snakemake.input.match,
                       snakemake.output.sites, snakemake.output.order, snakemake.output.counts)
    else:
        cohort(snakemake.input.orders, snakemake.input.counts, snakemake.input.minimac,
               snakemake.input.psam, snakemake.input.mapping, snakemake.output.samples, snakemake.output.funnel,
               snakemake.input.selection)
