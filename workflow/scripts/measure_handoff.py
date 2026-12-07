"""Match measured SNP records to the Eagle reference at the same coordinate."""
from qc_io import deterministic_text_gzip
import csv
import gzip
import sys


def sample_map(mapping, psam, vcf_samples, output):
    with open(mapping) as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    raw_to_iid = dict(rows)
    iid_to_raw = {iid: raw for raw, iid in rows}
    if len(raw_to_iid) != len(rows) or len(iid_to_raw) != len(rows):
        raise ValueError("ID map has duplicate raw IDs or IIDs")
    with open(vcf_samples) as stream:
        header = stream.read().splitlines()
    if len(set(header)) != len(header) or set(header) != raw_to_iid.keys():
        raise ValueError("Input VCF samples and ID map must agree exactly")
    with open(psam) as stream:
        ids = [r["IID"] for r in csv.DictReader(stream, delimiter="\t")]
    if len(ids) != len(set(ids)) or not set(ids) <= iid_to_raw.keys():
        raise ValueError("Post-QC sample missing from ID map or duplicated")
    with open(output, "w") as stream:
        for iid in ids:
            stream.write(iid_to_raw[iid] + "\n")


def otv_recalled(line):
    """Whether genotyping flagged the record's probe set as recovered by OTV recall."""
    return "OTV_RECALLED" in line.split("\t", 8)[7].split(";")


def match(ref_sites, ledger, target, output):
    reference = {}
    with open(ref_sites) as stream:
        for pos, ref, alt in csv.reader(stream, delimiter="\t"):
            reference.setdefault(pos, set()).add((ref, alt))
    seen = set()

    def matches(pos, ref, alt):
        return ref in {"A","C","G","T"} and alt in {"A","C","G","T"} and (ref, alt) in reference.get(pos, set())

    with deterministic_text_gzip(ledger) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "probe", "ref", "alt", "decision"))
        block = []

        def flush():
            # A probe set recovered by OTV recall is not used for an allele an
            # ordinary probe set also measures, whichever comes first. The
            # input is sorted by position, so one position's records suffice.
            ordinary = {(pos, ref, alt) for _, pos, _, ref, alt, line in block
                        if matches(pos, ref, alt) and not otv_recalled(line)}
            for chrom, pos, probe, ref, alt, line in block:
                alleles = reference.get(pos, set())
                key = pos, ref, alt
                if ref not in {"A","C","G","T"} or alt not in {"A","C","G","T"}:
                    reason = "unsupported_alleles"
                elif (ref, alt) in alleles:
                    if key in ordinary and otv_recalled(line):
                        reason = "otv_recalled_duplicate"
                    else:
                        reason = "duplicate_allele" if key in seen else "exact"
                        seen.add(key)
                elif (alt, ref) in alleles:
                    reason = "allele_order_differs"
                else:
                    reason = "alleles_differ" if alleles else "absent_from_reference"
                writer.writerow((chrom, pos, probe, ref, alt, reason))
                if reason == "exact":
                    output.write(line)
            block.clear()

        for line in target:
            if line.startswith("#"):
                output.write(line)
                continue
            chrom, pos, probe, ref, alt = line.split("\t", 5)[:5]
            if block and (block[0][0], block[0][1]) != (chrom, pos):
                flush()
            block.append((chrom, pos, probe, ref, alt, line))
        flush()


if __name__ == "__main__":
    if snakemake.params.mode == "samples":
        sample_map(snakemake.input.id_map, snakemake.input.psam, snakemake.input.header, snakemake.output.samples)
    else:
        with gzip.open(snakemake.input.vcf, "rt") as source, open(snakemake.output.vcf, "w") as dest:
            match(snakemake.input.alleles, snakemake.output.ledger, source, dest)
