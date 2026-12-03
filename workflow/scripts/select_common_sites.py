"""Select common markers from the VCF annotated by bcftools +fill-tags."""
import argparse
import csv
from qc_io import deterministic_text_gzip
import sys


def select(stream, output, manifest, ledger, missing, hwe, minimum, denominator, unobserved):
    with open(manifest) as f:
        populations = {r["population"]: int(r["n_arrays"]) for r in csv.DictReader(f, delimiter="\t")}
    groups = [g for g, n in populations.items() if g.startswith("G") and not g.endswith("_ARRAYS") and n >= max(1, minimum)]
    with deterministic_text_gzip(ledger) as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "probe", "ref", "alt", "missing_all", "missing_reference",
                         "ac_all", "an_all", "ac_reference", "an_reference", "hwe_failed_groups", "decision"))
        for line in stream:
            if line.startswith("#"):
                output.write(line)
                continue
            fields = line.rstrip("\n").split("\t", 8)
            tags = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
            fractions = {g: 1 - int(tags.get("NS_" + g, 0)) / populations[g] for g in ("ALL", "REFERENCE")}
            failed = []
            for g in groups:
                val = tags.get("HWE_" + g, ".")
                if val != "." and float(val) <= hwe:
                    failed.append(g)
            ac, an = int(tags.get("AC_ALL", 0)), int(tags.get("AN_ALL", 0))
            ref_ac = int(tags.get("AC_REFERENCE", 0))
            ref_an = int(tags.get("AN_REFERENCE", 0))
            reasons = []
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
    parser = argparse.ArgumentParser()
    for name in ("manifest", "ledger", "denominator"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--missing", type=float, required=True)
    parser.add_argument("--hwe", type=float, required=True)
    parser.add_argument("--minimum", type=int, required=True)
    parser.add_argument("--unobserved", type=int, choices=[0, 1], required=True)
    select(sys.stdin, sys.stdout, **vars(parser.parse_args()))
