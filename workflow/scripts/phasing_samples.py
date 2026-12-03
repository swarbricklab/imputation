"""Write the sample groups consumed by bcftools +fill-tags.

Use numeric group labels in bcftools tags so that arbitrary ancestry labels
can be represented. Reference IDs are raw array IDs, while KING writes IIDs.
"""
import csv
from collections import Counter


def membership(psam, id_map, unrelated, reference, groups, manifest):
    with open(id_map) as stream:
        pairs = [row for row in csv.reader(stream, delimiter="\t")]
    raw = dict(pairs)
    if len(raw) != len(pairs) or len(set(raw.values())) != len(pairs):
        raise ValueError("Array ID map must be one to one")
    with open(unrelated) as stream:
        king = {line.strip() for line in stream if line.strip()}
    with open(psam) as stream:
        samples = {r["IID"]: r["Provided_Ancestry"] for r in csv.DictReader(stream, delimiter="\t")}
    if not samples or not samples.keys() <= set(raw.values()) or not king <= samples.keys():
        raise ValueError("Post-QC or unrelated sample IDs differ from the ID map")
    eligible = set(king)
    if reference:
        with open(reference) as stream:
            selected = {line.strip() for line in stream if line.strip()}
        if not selected <= raw.keys():
            raise ValueError("Unknown reference array")
        eligible &= {raw[a] for a in selected}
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
    membership(snakemake.input.psam, snakemake.input.id_map, snakemake.input.unrelated,
               next(iter(snakemake.input.reference), None), snakemake.output.groups,
               snakemake.output.manifest)
