"""Keep the reports a tool already writes: copy each one to the qc/ folder,
compressed where the kept name ends in .gz.

The rules keep_qc_reports (QC workflow) and keep_imputation_reports
(imputation workflow) run this script. Each output is the copy of the input
of the same name. The tools write these files whatever this script does: it
only reads them before Snakemake deletes them as temporary files.

The missingness exclusion list is the difference between the two PSAMs.
"""

from write_array_sex_qc import sample_ids

from qc_io import copy_file, gzip_file, write_text


def keep_file(source, path):
    """Copy source to path, compressing it when only path ends in .gz."""
    if str(path).endswith(".gz") and not str(source).endswith(".gz"):
        gzip_file(source, path)
    else:
        copy_file(source, path)


def id_list_header(psam_path):
    """The header line plink2 writes in a sample id list (.id) for samples
    read from this .psam: its columns up to IID, after a #."""
    with open(psam_path, encoding="utf-8") as handle:
        columns = handle.readline().rstrip("\n").lstrip("#").split("\t")
    if "IID" not in columns:
        raise ValueError(f"{psam_path}: no IID column in the header")
    return "#" + "\t".join(columns[: columns.index("IID") + 1])


def keep_reports(inputs, outputs):
    for name, path in outputs.items():
        if name == "mindrem":
            before, after = sample_ids(inputs["before"]), sample_ids(inputs["after"])
            if not after.items() <= before.items():
                raise ValueError("Post-missingness FID/IID absent from input")
            header = id_list_header(inputs["before"])
            has_fid = "FID" in header.lstrip("#").split("\t")
            lines = [header]
            for iid, fid in before.items():
                if iid not in after:
                    lines.append(f"{fid}\t{iid}" if has_fid else iid)
            write_text(path, lines)
        else:
            keep_file(inputs[name], path)


if __name__ == "__main__":
    outputs = dict(snakemake.output.items())
    keep_reports(dict(snakemake.input.items()), outputs)
    write_text(snakemake.log[0], [f"kept {path}" for path in outputs.values()])
