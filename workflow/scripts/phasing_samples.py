"""Write the sample groups consumed by bcftools +fill-tags.

Use numeric group labels in bcftools tags so that arbitrary ancestry labels
can be represented. Reference IDs are raw array IDs, while KING writes IIDs.
"""
import csv
import hashlib
import json
from pathlib import Path
from collections import Counter


def independent_reference(candidates, pairs, cutoff):
    """Select a deterministic maximal unrelated set within the eligible arrays."""
    adjacent = {iid: set() for iid in candidates}
    with open(pairs) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            a, b = row["IID1"], row["IID2"]
            if a in candidates and b in candidates and float(row["KINSHIP"]) >= cutoff:
                adjacent[a].add(b)
                adjacent[b].add(a)
    kept = set()
    for iid in sorted(candidates, key=lambda i: (len(adjacent[i]), i)):
        if not adjacent[iid] & kept:
            kept.add(iid)
    return kept


def checked_cutoff(pairs, qc_record, explicit_cutoff, explicit_floor):
    if qc_record:
        record = json.loads(Path(qc_record).read_text())
        actual = hashlib.sha256(Path(pairs).read_bytes()).hexdigest()
        if actual != record["tables"]["plink2/relatedness_check.kin0"]["file_sha256"]:
            raise ValueError("KING pairs file differs from the QC run record")
        floor = float(record["parameters"]["king_table_cutoff"])
        cutoff = float(record["parameters"]["king_cutoff"]) if explicit_cutoff is None else explicit_cutoff
    else:
        if explicit_cutoff is None or explicit_floor is None:
            raise ValueError("Historical KING input requires both kinship_cutoff and kinship_table_floor")
        floor, cutoff = explicit_floor, explicit_cutoff
    if floor > cutoff:
        raise ValueError("KING table reporting floor exceeds the unrelated selection cutoff")
    return cutoff


def membership(psam, id_map, unrelated, reference, groups, manifest, pairs=None, cutoff=0.0884):
    with open(id_map) as stream:
        mappings = [row for row in csv.reader(stream, delimiter="\t")]
    raw = dict(mappings)
    if len(raw) != len(mappings) or len(set(raw.values())) != len(mappings):
        raise ValueError("Array ID map must be one to one")
    with open(unrelated) as stream:
        king = {line.strip() for line in stream if line.strip()}
    with open(psam) as stream:
        samples = {r["IID"]: r["Provided_Ancestry"] for r in csv.DictReader(stream, delimiter="\t")}
    if not samples or not samples.keys() <= set(raw.values()) or not king <= samples.keys():
        raise ValueError("Post-QC or unrelated sample IDs differ from the ID map")
    short = sorted(iid for iid in samples if len(iid) < 3)
    if short:
        raise ValueError("bcftools +fill-tags -S cannot read a sample name of one or two characters: "
                         + ", ".join(short))
    eligible = set(king)
    if reference:
        with open(reference) as stream:
            selected = {line.strip() for line in stream if line.strip()}
        if not selected <= raw.keys():
            raise ValueError("Unknown reference array")
        eligible = independent_reference({raw[a] for a in selected} & samples.keys(), pairs, cutoff)
    if not eligible:
        raise ValueError("No eligible unrelated reference arrays")
    numbers = {label: "G" + str(k) for k, label in enumerate(sorted(set(samples.values())))}
    sizes = Counter(samples[i] for i in eligible)
    with open(groups, "w") as out:
        for iid in sorted(samples):
            tags = ["ALL", numbers[samples[iid]] + "_ARRAYS"]
            if iid in eligible:
                tags.extend(("REFERENCE", numbers[samples[iid]]))
            out.write(iid + "\t" + ",".join(tags) + "\n")
    with open(manifest, "w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("population", "ancestry_group", "n_arrays"))
        writer.writerow(("ALL", "", len(samples)))
        writer.writerow(("REFERENCE", "", len(eligible)))
        for label, number in numbers.items():
            writer.writerow((number, label, sizes[label]))
            writer.writerow((number + "_ARRAYS", label, list(samples.values()).count(label)))


if __name__ == "__main__":
    pairs = next(iter(snakemake.input.pairs), None)
    cutoff = checked_cutoff(pairs, next(iter(snakemake.input.qc_record), None), snakemake.params.cutoff,
                            snakemake.params.floor) if pairs else None
    membership(snakemake.input.psam, snakemake.input.id_map, snakemake.input.unrelated,
               next(iter(snakemake.input.reference), None), snakemake.output.groups,
               snakemake.output.manifest, pairs, cutoff)
