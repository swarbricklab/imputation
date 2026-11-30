"""Keep the reports a tool already writes: copy each one to the qc/ folder,
compressed where the kept name ends in .gz.

The rules keep_qc_reports (QC workflow) and keep_imputation_reports
(imputation workflow) run this script. Each output is the copy of the input
of the same name. The tools write these files whatever this script does: it
only reads them before Snakemake deletes them as temporary files.

plink2 --mind writes its list of removed arrays (.mindrem.id) only when it
removes one. The rule names that file in params.optional, and when it is
absent the kept file holds plink2's header line alone, so a reader finds the
same file with no array listed.
"""

import os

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


def keep_optional(source, path, header):
    """Copy source to path if the tool wrote it, else write the header alone."""
    if os.path.exists(source):
        keep_file(source, path)
    else:
        write_text(path, [header])


def keep_reports(inputs, outputs, optional, psam=None):
    """inputs and outputs map a name to a path; optional maps an output name
    to the path of a file the tool may not have written."""
    for name, path in outputs.items():
        if name in optional:
            keep_optional(optional[name], path, id_list_header(psam))
        else:
            keep_file(inputs[name], path)


# Snakemake's script directive defines the snakemake object
if __name__ == "__main__":
    outputs = dict(snakemake.output.items())
    optional = dict(snakemake.params.get("optional", {}))
    keep_reports(
        dict(snakemake.input.items()), outputs, optional, snakemake.input.get("psam")
    )
    lines = [f"kept {path}" for path in outputs.values()]
    lines += [
        f"{name}: {path} was not written by the tool; header line kept"
        for name, path in optional.items()
        if not os.path.exists(path)
    ]
    write_text(snakemake.log[0], lines)
