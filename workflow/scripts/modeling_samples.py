"""Keep the selected post-heterozygosity sample set as a checked contract."""
import csv


def write(psam, mapping, passed, removal, output):
    with open(psam) as source:
        samples = list(csv.DictReader(source, delimiter="\t"))
    with open(mapping) as source:
        names = {iid: array for array, iid in csv.reader(source, delimiter="\t")}
    with open(passed) as source:
        keep = source.read().splitlines()
    ids = {r["IID"] for r in samples}
    if len(ids) != len(samples) or len(set(keep)) != len(keep) or not set(keep) <= ids or not ids <= names.keys():
        raise ValueError("Invalid sample identity in heterozygosity check")
    keep = set(keep) if removal else ids
    if not keep:
        raise ValueError("Heterozygosity check removed every target")
    with open(output, "w") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(("array_id", "plink_iid", "ancestry_group", "enters_model"))
        for row in sorted(samples, key=lambda r: names[r["IID"]]):
            iid = row["IID"]
            writer.writerow((names[iid], iid, row["Provided_Ancestry"], str(iid in keep).lower()))


if __name__ == "__main__":
    write(snakemake.input.psam, snakemake.input.mapping, snakemake.input.passed, snakemake.params.remove_outliers, snakemake.output[0])
