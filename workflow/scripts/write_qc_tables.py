"""Write the imputation workflow's QC tables from the pieces each ancestry
group's collector wrote, and check them against the column dictionary.

Rule write_qc_tables of the imputation workflow runs this script. It writes:

- site_funnel.imputation.tsv: the sites into and out of each step that can
  remove a probe set or a site, per ancestry group, or for all groups after
  the merge;
- probeset_groups.imputation.tsv.gz: one row per probe set and ancestry group
  that reached the site filter;
- probeset_groups.imputation.removed.tsv.gz: one row per probe set and
  ancestry group that a step before the site filter removed;
- arrays.imputation.phasing.tsv: each array's place in the sample order of
  its group's phasing files.

Each group's pieces are already sorted by probe set or array id, so the
tables are merged in key order without holding every row. The script stops
if a table breaks a rule of workflow/scripts/check_qc_tables.py.
"""

import heapq

from check_qc_tables import check_tables
from collect_group_qc import PROBE_COLUMNS, REMOVED_COLUMNS, SAMPLE_COLUMNS
from qc_io import open_text, read_rows, write_gzip, write_text

# Every step the funnel counts, in workflow order
STEPS = [
    "subset_plink_by_ancestry",
    "crossmap",
    "sort_bed",
    "harmonize_hg38",
    "plink_to_vcf",
    "vcf_fixref_hg38",
    "filter_preimpute_vcf",
    "het_filter",
    "split_by_chr",
    "eagle_prephasing",
    "minimac_imputation",
    "reinsert_XY",
    "filter_maf_r2",
    "filter_exons_indels",
    "rename_chromosomes",
]
FUNNEL_TABLE_COLUMNS = ["step", "ancestry_group", "step_order"]
FUNNEL_TABLE_COLUMNS += ["n_sites_in", "n_sites_out"]


def _key(line):
    fields = line.split("\t", 2)
    return fields[0].encode("utf-8"), fields[1].encode("utf-8")


def _lines(path):
    with open_text(path) as handle:
        for line in handle:
            yield line.rstrip("\n")


def merged_lines(paths):
    """The lines of files each sorted by their first two fields, merged in
    that order."""
    return heapq.merge(*(_lines(p) for p in paths), key=_key)


def funnel_rows(group_funnels, minimac_counts, merged_steps):
    """The rows of the site funnel. group_funnels and minimac_counts are
    paths per group, in the same order; merged_steps is one path."""
    rows = []
    for funnel_path, count_path in zip(group_funnels, minimac_counts):
        group_rows = read_rows(funnel_path)
        rows += group_rows
        phased = {r[0]: r for r in group_rows}["eagle_prephasing"]
        with open(count_path, encoding="utf-8") as handle:
            n_imputed = handle.read().strip()
        rows.append(["minimac_imputation", phased[1], phased[3], n_imputed])
    rows += read_rows(merged_steps)
    order = {step: str(i) for i, step in enumerate(STEPS, start=1)}
    table = [[r[0], r[1], order[r[0]], r[2], r[3]] for r in rows]
    return sorted(table, key=lambda r: (r[0].encode("utf-8"), r[1].encode("utf-8")))


def write_tables(inp, out):
    """inp: lists of piece paths per group (funnel, minimac, probes, removed,
    samples), the merged steps' counts and the dictionary. out: the four
    table paths. Returns the check's fault lines, an empty list if none."""
    rows = funnel_rows(inp["funnel"], inp["minimac"], inp["merged_steps"])
    write_text(
        out["site_funnel"],
        ["\t".join(FUNNEL_TABLE_COLUMNS)] + ["\t".join(r) for r in rows],
    )
    write_gzip(
        out["probeset_groups"],
        _with_header(PROBE_COLUMNS, merged_lines(inp["probes"])),
    )
    write_gzip(
        out["removed"],
        _with_header(REMOVED_COLUMNS, merged_lines(inp["removed"])),
    )
    samples = sorted(
        (line for p in inp["samples"] for line in _lines(p)),
        key=lambda line: line.split("\t", 1)[0].encode("utf-8"),
    )
    write_text(out["arrays_phasing"], ["\t".join(SAMPLE_COLUMNS)] + samples)
    return check_tables(
        inp["dictionary"],
        [
            out[k]
            for k in ("site_funnel", "probeset_groups", "removed", "arrays_phasing")
        ],
    )


def _with_header(columns, lines):
    yield "\t".join(columns)
    yield from lines


# Snakemake's script directive defines the snakemake object
if __name__ == "__main__":
    faults = write_tables(dict(snakemake.input.items()), dict(snakemake.output.items()))
    write_text(
        snakemake.log[0],
        [f"wrote {path}" for path in snakemake.output]
        + (faults or ["check_qc_tables: no fault"]),
    )
    if faults:
        raise SystemExit("\n".join(["write_qc_tables: a table breaks a rule"] + faults))
