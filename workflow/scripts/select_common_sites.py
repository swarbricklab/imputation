"""Select common markers from the VCF annotated by bcftools +fill-tags."""
import gzip
import csv
from contextlib import ExitStack
from qc_io import deterministic_text_gzip
import sys


def select(stream, output, manifest, ledger, missing, hwe, minimum, denominator, unobserved, group_ledger=None):
    with open(manifest) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        populations = {r["population"]: int(r["n_arrays"]) for r in rows}
    groups = [g for g, n in populations.items() if g.startswith("G") and not g.endswith("_ARRAYS") and n >= max(1, minimum)]
    with ExitStack() as stack:
        f = stack.enter_context(deterministic_text_gzip(ledger))
        group_writer = None
        if group_ledger:
            group_writer = csv.writer(stack.enter_context(deterministic_text_gzip(group_ledger)), delimiter="\t", lineterminator="\n")
            group_writer.writerow(("probeset_id", "ancestry_group", "chrom", "pos", "ref", "alt",
                                   "n_ref_arrays", "n_called_ref_arrays", "ac_ref", "an_ref", "hwe", "passes_hwe"))
        tested = {r["population"]: r["ancestry_group"] for r in rows if r["ancestry_group"] and not r["population"].endswith("_ARRAYS")}
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "probe", "ref", "alt", "missing_all", "missing_reference",
                         "ac_all", "an_all", "ac_reference", "an_reference", "hwe_failed_groups", "decision"))
        for line in stream:
            if line.startswith("#"):
                output.write(line)
                continue
            fields = line.rstrip("\n").split("\t", 8)
            info = fields[7].split(";")
            tags = dict(item.split("=", 1) for item in info if "=" in item)
            fractions = {g: (populations[g] - int(tags.get("NS_" + g, 0))) / populations[g] for g in ("ALL", "REFERENCE")}
            failed = []
            for g, label in tested.items():
                called = int(tags.get("NS_" + g, 0))
                usable = g in groups and called >= max(1, minimum)
                value = tags.get("HWE_" + g, ".") if usable else "."
                passed = None if value == "." else float(value) > hwe
                if passed is False:
                    failed.append(g)
                if group_writer:
                    group_writer.writerow((fields[2], label, fields[0], fields[1], fields[3], fields[4],
                                           populations[g], called, tags.get("AC_" + g, 0), tags.get("AN_" + g, 0),
                                           "" if value == "." else value, "" if passed is None else str(passed).lower()))
            ac, an = int(tags.get("AC_ALL", 0)), int(tags.get("AN_ALL", 0))
            ref_ac = int(tags.get("AC_REFERENCE", 0))
            ref_an = int(tags.get("AN_REFERENCE", 0))
            reasons = []
            # Genotyping flags a probe set it recovered by OTV recall. Its calls
            # disagree with sequencing at about one in five sequenced variants,
            # so it stays out of phasing and reaches the wide file as measured.
            if "OTV_RECALLED" in info:
                reasons.append("otv_recalled")
            if fractions[denominator] >= missing:
                reasons.append("missing")
            if failed:
                reasons.append("hwe")
            if unobserved and (ref_ac == 0 or ref_ac == ref_an):
                reasons.append("unobserved_allele")
            if len(fields[3]) != 1 or len(fields[4]) != 1 or not {fields[3], fields[4]} <= set("ACGT"):
                reasons.append("non_snp")
            writer.writerow((*fields[:5], fractions["ALL"], fractions["REFERENCE"], ac, an, ref_ac, ref_an,
                             ",".join(failed), ",".join(reasons) or "keep"))
            if not reasons:
                output.write(line)


if __name__ == "__main__":
    with gzip.open(snakemake.input.vcf, "rt") as stream, deterministic_text_gzip(snakemake.output.vcf) as dest:
        select(stream, dest, snakemake.input.manifest, snakemake.output.ledger, **dict(snakemake.params.items()), group_ledger=snakemake.output.group_ledger)
