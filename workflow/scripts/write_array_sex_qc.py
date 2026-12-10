"""Write a PLINK sex-check diagnostic for every original array."""
import csv
import math


def sample_ids(path):
    with open(path) as source:
        columns = next(source).lstrip("#").split()
        index = columns.index("IID")
        family = columns.index("FID") if "FID" in columns else None
        ids = []
        for line in source:
            if line.strip():
                fields = line.split()
                ids.append((fields[index], fields[family] if family is not None else "0"))
    if len(dict(ids)) != len(ids):
        raise ValueError(f"Duplicate IID in {path}")
    return dict(ids)


def write_array_sex_qc(psam, id_map, sexcheck, surviving_psam, output):
    names = {}
    with open(id_map) as source:
        for line in source:
            array_id, iid = line.rstrip("\n").split("\t")
            if iid in names:
                raise ValueError("Duplicate PLINK IID in ID map")
            names[iid] = array_id
    if len(set(names.values())) != len(names):
        raise ValueError("Duplicate original VCF sample name in ID map")
    inputs = sample_ids(psam)
    survivors = sample_ids(surviving_psam)
    if any(inputs.get(iid) != fid for iid, fid in survivors.items()):
        raise ValueError("Post-missingness PSAM contains an unexpected FID/IID")

    calls = {"0": "", "1": "Male", "2": "Female"}
    checks = {}
    with open(sexcheck) as source:
        columns = next(source).split()
        indices = [columns.index(field) for field in ("IID", "PEDSEX", "SNPSEX", "F")]
        for line in source:
            fields = line.split()
            iid, provided, inferred, statistic = (fields[index] for index in indices)
            if survivors.get(iid) != fields[columns.index("FID")]:
                raise ValueError("Sex check contains a FID/IID outside the post-missingness PSAM")
            if iid in checks:
                raise ValueError("Duplicate IID in PLINK sex check")
            if provided not in calls or inferred not in calls:
                raise ValueError("Unexpected PLINK sex code")
            if statistic.lower() == "na" or not math.isfinite(float(statistic)):
                statistic = ""
            mismatch = "" if "0" in (provided, inferred) else str(provided != inferred).lower()
            checks[iid] = (calls[inferred], statistic, mismatch, "checked")
    if checks.keys() != survivors.keys():
        raise ValueError("PLINK sex-check and post-missingness PSAM IDs must agree")
    if not inputs.keys() <= names.keys():
        raise ValueError("Missing input IID in ID map")
    with open(output, "w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["array_id", "sex_plink", "sex_plink_f", "sex_mismatch", "sex_check_status"])
        for iid in sorted(inputs, key=lambda iid: names[iid].encode("utf-8")):
            writer.writerow([names[iid], *checks.get(iid, ("", "", "", "removed_by_missingness"))])


if __name__ == "__main__":
    write_array_sex_qc(snakemake.input.psam, snakemake.input.id_map, snakemake.input.sexcheck,
                       snakemake.input.survivors, snakemake.output[0])
