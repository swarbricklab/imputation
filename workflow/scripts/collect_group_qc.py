"""Collect what the steps of one ancestry group did to its probe sets, from
the steps' own files, before Snakemake deletes them as temporary files.

Rule collect_group_qc of the imputation workflow runs this script once per
group. It writes four pieces, which rule write_qc_tables joins over the
groups:

- removed: one row per probe set of the post-QC files that a step before the
  site filter removed from the group, with the step and the step's own reason
  where it writes one (CrossMap's .unmap file, GenotypeHarmonizer's snpLog).
- probes: one row per record the site filter read (filter_preimpute_vcf), with
  the values its three tests read, the tests' verdicts, why the filter removed
  the record if it did, and the record's rows in the files offered to phasing
  (Eagle's input) and accepted by it (Eagle's output).
- samples: the arrays of the group in the order of the phasing files.
- funnel: the sites in and out of each step, one count per file.

GenotypeHarmonizer replaces a probe set's id with the reference panel's id
(--update-id) and lists each change in its _idUpdates.txt. The ids of its
output are turned back into probe set ids with that list, walking its output
in order; two probe sets that met one reference variant share an id, and the
list gives them in output order. Every later file holds a subset of the
records of the file before it, in the same order, so each later record is
matched to its probe set by walking the two files side by side.

Every count is checked against the rows it should equal, and a probe set of
the post-QC files that has no row in either table stops the script: the
tables then cannot leave a probe set out or disagree with the files.
"""

import sys

from qc_io import (
    IdMapper,
    csi_record_count,
    id_update_map,
    read_bim,
    read_pvar_ids,
    read_rows,
    vcf_records,
    write_text,
)

PROBE_COLUMNS = [
    "probeset_id",
    "ancestry_group",
    "chrom",
    "pos",
    "ref",
    "alt",
    "vcf_id_raw",
    "unrelated_stats_status",
    "hwe_pvalue_unrelated",
    "share_minor_allele_unrelated",
    "n_alt_alleles_unrelated",
    "n_called_alleles_unrelated",
    "n_arrays_missing",
    "share_arrays_missing",
    "passes_hwe",
    "passes_missing",
    "passes_maf",
    "passes_filter",
    "removed_by",
    "phasing_outcome",
    "phasing_input_row",
    "phasing_output_row",
]
REMOVED_COLUMNS = ["probeset_id", "ancestry_group", "step", "reason_raw"]
SAMPLE_COLUMNS = ["array_id", "ancestry_group", "phasing_column"]

# The soft filter names rule qc_site_filter_values gives the three tests
TESTS = {"fail_hwe": "hwe", "fail_missing": "missing", "fail_maf": "maf"}
# The fields of rule qc_site_filter_values' table of the filter's input
VALUE_FIELDS = ["chrom", "pos", "id", "ref", "alt", "hwe", "maf", "ac", "an", "ns"]
VALUE_FIELDS += ["filter"]
HWE, MAF, AC, AN, NS, FILTER = range(5, 11)
# REF values the site filter removes, after the three tests
REMOVED_REF = {"N", "I", "D"}


class CollectError(Exception):
    """The files of the group do not fit together as the workflow writes them."""


def _bool(value):
    return "true" if value else "false"


def _value(text):
    """A bcftools query value, with its missing value . as the empty string."""
    return "" if text == "." else text


def walk(later, earlier, same, what):
    """Match each record of later to a record of earlier, in order.

    later must be a subsequence of earlier under same(later_record,
    earlier_record). Returns, for each record of later, the index of its
    match in earlier.
    """
    matches = []
    j = 0
    for record in later:
        while j < len(earlier) and not same(record, earlier[j]):
            j += 1
        if j == len(earlier):
            raise CollectError(f"{what}: {record} has no match in the order expected")
        matches.append(j)
        j += 1
    return matches


def unmap_reasons(path, n_input_fields=6):
    """CrossMap's reason for each probe set it could not lift: the fields
    after the input bed line's own in its .unmap file, by probe set id."""
    reasons = {}
    for fields in read_rows(path):
        if len(fields) >= 4:
            reasons[fields[3]] = " ".join(fields[n_input_fields:])
    return reasons


def harmonizer_reasons(path, updates):
    """GenotypeHarmonizer's message for each probe set it excluded, from its
    snpLog, by probe set id. The log names an excluded probe set by the id it
    had then, which can be the reference panel's."""
    mapper = IdMapper(updates)
    reasons = {}
    rows = read_rows(path)
    if not rows or rows[0][:5] != ["chr", "pos", "id", "alleles", "action"]:
        raise CollectError(f"{path}: unexpected header {rows[:1]}")
    for fields in rows[1:]:
        chrom, pos, variant_id, _alleles, action = fields[:5]
        if action == "Excluded":
            message = fields[5] if len(fields) > 5 else ""
            reasons[mapper.original(chrom, pos, variant_id)] = message
    return reasons


def removed_rows(group, ids_before, ids_after, step, reasons=None):
    """A removed row for each id of ids_before (in order) not in ids_after."""
    kept = set(ids_after)
    reasons = reasons or {}
    return [[i, group, step, reasons.get(i, "")] for i in ids_before if i not in kept]


def filter_outcome(records, filters, output_sites, stats_computed):
    """The verdict of the site filter on each record it read.

    records are (chrom, pos, id, ref, alt); filters are the FILTER column of
    the soft-filtered stream, whose words fail_hwe, fail_missing and fail_maf
    mark a failed test. output_sites are the records of the filter's output.
    Returns, per record, (passes per test, passes_filter, removed_by).
    """
    tests = []
    candidates = []
    for k, (record, words) in enumerate(zip(records, filters)):
        failed = {TESTS[w] for w in words.split(";") if w in TESTS}
        passes = {
            "hwe": ("hwe" not in failed) if stats_computed else None,
            "missing": "missing" not in failed,
            "maf": ("maf" not in failed) if stats_computed else None,
        }
        if not stats_computed and failed - {"missing"}:
            raise CollectError(f"{record}: a skipped test is marked failed")
        tests.append(passes)
        ref, alt = record[3], record[4]
        if not failed and ref not in REMOVED_REF and alt != ".":
            candidates.append(k)
    # The output is the candidates less those the duplicate and allele-count
    # steps removed, in order
    matches = walk(
        output_sites,
        [records[k] for k in candidates],
        lambda a, b: a == b,
        "site filter output against the records that passed its tests",
    )
    kept = {candidates[m] for m in matches}
    kept_positions = {records[k][:2] for k in kept}
    candidate_positions = {}
    for k in candidates:
        candidate_positions.setdefault(records[k][:2], []).append(k)

    outcomes = []
    for k, record in enumerate(records):
        passes = tests[k]
        ref, alt = record[3], record[4]
        if k in kept:
            outcomes.append((passes, True, ""))
        elif False in passes.values():
            outcomes.append((passes, False, "tests"))
        elif ref in REMOVED_REF:
            outcomes.append((passes, False, "ref_allele"))
        elif alt == ".":
            outcomes.append((passes, False, "missing_alt"))
        elif record[:2] in kept_positions:
            outcomes.append((passes, False, "duplicate_position"))
        elif len(candidate_positions[record[:2]]) > 1:
            outcomes.append((passes, False, "shared_position"))
        elif "," in alt:
            outcomes.append((passes, False, "allele_count"))
        else:
            raise CollectError(
                f"{record} passed every test of the site filter and is missing "
                "from its output for no reason the filter gives"
            )
    return outcomes


def collect(inp, group, chromosomes, int2chr, id_map, csi):
    """Return (removed, probes, samples, funnel) rows for one group.

    inp maps an input name to a path, or to a list of paths per chromosome
    for split_vcfs, split_csis and phased_vcfs. csi(path) reads a record count
    from an index.
    """
    funnel = []
    removed = []

    # Steps before allele alignment: probe set ids throughout
    post_qc = read_pvar_ids(inp["post_qc_pvar"])
    subset = read_pvar_ids(inp["subset_pvar"])
    removed += removed_rows(group, post_qc, subset, "subset_plink_by_ancestry")
    funnel.append(["subset_plink_by_ancestry", len(post_qc), len(subset)])

    crossmapped = [v[1] for v in read_bim(inp["crossmap_bim"])]
    removed += removed_rows(
        group, subset, crossmapped, "crossmap", unmap_reasons(inp["crossmap_unmap"])
    )
    funnel.append(["crossmap", len(subset), len(crossmapped)])

    sorted_ids = [v[1] for v in read_bim(inp["sorted_bim"])]
    removed += removed_rows(group, crossmapped, sorted_ids, "sort_bed")
    funnel.append(["sort_bed", len(crossmapped), len(sorted_ids)])

    # Allele alignment: back to probe set ids through the update list
    updates = id_update_map(inp["id_updates"])
    harmonized = read_bim(inp["harmonized_bim"])
    mapper = IdMapper(updates)
    harmonized_ids = [mapper.original(c, p, i) for c, i, p in harmonized]
    unknown = set(harmonized_ids) - set(sorted_ids)
    if unknown or len(set(harmonized_ids)) != len(harmonized_ids):
        raise CollectError(
            "GenotypeHarmonizer's output does not map back to distinct probe "
            f"sets of its input ({len(unknown)} unknown)"
        )
    removed += removed_rows(
        group,
        sorted_ids,
        harmonized_ids,
        "harmonize_hg38",
        harmonizer_reasons(inp["snp_log"], updates),
    )
    funnel.append(["harmonize_hg38", len(sorted_ids), len(harmonized)])

    # Autosomes to VCF, then the reference check
    harmonised = [tuple(r[:3]) for r in read_rows(inp["harmonised_sites"])]
    on_bim = walk(
        harmonised,
        harmonized,
        lambda r, v: (r[0], r[1], r[2]) == (v[0], v[2], v[1]),
        "VCF of the aligned alleles against GenotypeHarmonizer's output",
    )
    harmonised_ids = [harmonized_ids[j] for j in on_bim]
    removed += removed_rows(group, harmonized_ids, harmonised_ids, "plink_to_vcf")
    n_harmonised = csi(inp["harmonised_csi"])
    if n_harmonised != len(harmonised):
        raise CollectError(f"harmonised VCF: {n_harmonised} records by its index")
    funnel.append(["plink_to_vcf", len(harmonized), n_harmonised])

    # One row per record the site filter read: the five record fields, then
    # HWE, MAF, AC and AN over the unrelated arrays, NS over every array of
    # the group, and the FILTER column of the soft-filtered stream
    values = [tuple(fields) for fields in read_rows(inp["filter_values"])]
    if any(len(v) != len(VALUE_FIELDS) for v in values):
        raise CollectError("the site filter's values have the wrong number of fields")
    records = [v[:5] for v in values]
    on_harmonised = walk(
        records,
        harmonised,
        lambda r, h: r[:3] == h[:3],
        "reference-checked VCF against the VCF of the aligned alleles",
    )
    record_ids = [harmonised_ids[j] for j in on_harmonised]
    removed += removed_rows(group, harmonised_ids, record_ids, "vcf_fixref_hg38")
    n_fixref = csi(inp["fixref_csi"])
    if n_fixref != len(records):
        raise CollectError(f"reference-checked VCF: {n_fixref} records by its index")
    funnel.append(["vcf_fixref_hg38", n_harmonised, n_fixref])

    # The site filter
    group_facts = dict(read_rows(inp["filter_group"]))
    n_arrays = int(group_facts["n_arrays"])
    stats_status = group_facts["unrelated_stats_status"]
    output_sites = [tuple(r) for r in read_rows(inp["filtered_sites"])]
    outcomes = filter_outcome(
        records, [v[FILTER] for v in values], output_sites, stats_status == "computed"
    )
    n_filtered = csi(inp["filtered_csi"])
    if n_filtered != len(output_sites):
        raise CollectError(f"site filter output: {n_filtered} records by its index")
    funnel.append(["filter_preimpute_vcf", n_fixref, n_filtered])
    n_het = csi(inp["het_filtered_csi"])
    funnel.append(["het_filter", n_filtered, n_het])

    # Phasing: the records offered to Eagle are those the filter kept, split
    # by chromosome; Eagle's output holds those it accepted
    kept = [k for k, o in enumerate(outcomes) if o[1]]
    phasing = {}
    samples = None
    n_offered = 0
    n_phased = 0
    for chrom, split, split_csi, phased in zip(
        chromosomes, inp["split_vcfs"], inp["split_csis"], inp["phased_vcfs"]
    ):
        split_samples, offered = vcf_records(split)
        expected = [k for k in kept if records[k][0] == str(chrom)]
        if offered != [records[k] for k in expected]:
            raise CollectError(
                f"chromosome {chrom}: the file offered to phasing differs from the "
                "site filter's output on the chromosome"
            )
        if csi(split_csi) != len(offered):
            raise CollectError(f"chromosome {chrom}: the split file's index differs")
        phased_samples, accepted = vcf_records(phased)
        if phased_samples != split_samples:
            raise CollectError(f"chromosome {chrom}: Eagle wrote another sample order")
        if samples is None:
            samples = split_samples
        elif split_samples != samples:
            raise CollectError(f"chromosome {chrom}: another sample order")
        rows_out = walk(accepted, offered, lambda a, b: a == b, "Eagle's output")
        for row_in, k in enumerate(expected, start=1):
            phasing[k] = [row_in, ""]
        for row_out, row_in in enumerate(rows_out, start=1):
            phasing[expected[row_in]][1] = row_out
        n_offered += len(offered)
        n_phased += len(accepted)
    funnel.append(["split_by_chr", n_het, n_offered])
    funnel.append(["eagle_prephasing", n_offered, n_phased])

    probes = []
    for k, (record, row, outcome) in enumerate(zip(records, values, outcomes)):
        passes, passes_filter, removed_by = outcome
        if k in phasing:
            row_in, row_out = phasing[k]
            phasing_outcome = "phased" if row_out != "" else "dropped_by_phaser"
        elif passes_filter:
            row_in, row_out, phasing_outcome = "", "", "chromosome_not_in_run"
        else:
            row_in, row_out, phasing_outcome = "", "", ""
        ns = _value(row[NS])
        n_missing = n_arrays - int(ns) if ns != "" else ""
        share_missing = (
            repr(n_missing / n_arrays) if n_missing != "" and n_arrays else ""
        )
        probes.append(
            [
                record_ids[k],
                group,
                int2chr.get(record[0], record[0]),
                record[1],
                record[3],
                record[4],
                record[2],
                stats_status,
                _value(row[HWE]),
                _value(row[MAF]),
                _value(row[AC]),
                _value(row[AN]),
                str(n_missing),
                share_missing,
            ]
            + ["" if passes[t] is None else _bool(passes[t]) for t in TESTS.values()]
            + [_bool(passes_filter), removed_by, phasing_outcome, row_in, row_out]
        )

    # Every probe set of the post-QC files has one row in one of the tables
    n_rows = len(removed) + len(probes)
    if n_rows != len(post_qc) or len({r[0] for r in removed + probes}) != n_rows:
        raise CollectError(
            f"{len(post_qc)} probe sets in the post-QC files against {len(removed)} "
            f"removed rows and {len(probes)} rows read by the site filter"
        )
    sample_rows = [
        [id_map.get(name, name), group, str(column)]
        for column, name in enumerate(samples or [], start=1)
    ]
    funnel = [[step, group, str(n_in), str(n_out)] for step, n_in, n_out in funnel]
    return removed, probes, sample_rows, funnel


def by_id(rows):
    """Rows sorted by their first field in byte order (C locale)."""
    return sorted(rows, key=lambda r: r[0].encode("utf-8"))


def read_int2chr(path):
    """The module's map of chromosome numbers to chr names (refs.int2chr)."""
    pairs = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                pairs[fields[0]] = fields[1]
    return pairs


def read_id_map(path):
    """The id map's second column (the PLINK-safe id the phasing files use)
    to its first (the array id), as rule restore_vcf_header maps them."""
    pairs = {}
    for fields in read_rows(path):
        if len(fields) >= 2:
            pairs[fields[1]] = fields[0]
    return pairs


def main(sm):
    inp = {name: path for name, path in sm.input.items()}
    removed, probes, samples, funnel = collect(
        inp,
        sm.wildcards.ancestry,
        sm.params.chromosomes,
        read_int2chr(inp["int2chr"]),
        read_id_map(inp["id_map"]),
        csi_record_count,
    )
    write_text(sm.output.removed, ["\t".join(r) for r in by_id(removed)])
    write_text(sm.output.probes, ["\t".join(map(str, r)) for r in by_id(probes)])
    write_text(sm.output.samples, ["\t".join(r) for r in by_id(samples)])
    write_text(sm.output.funnel, ["\t".join(r) for r in funnel])
    write_text(
        sm.log[0],
        [
            f"group {sm.wildcards.ancestry}: {len(removed)} probe sets removed before "
            f"the site filter, {len(probes)} read by it, {len(samples)} arrays"
        ]
        + ["\t".join(r) for r in funnel],
    )


# Snakemake's script directive defines the snakemake object
if __name__ == "__main__":
    try:
        main(snakemake)
    except CollectError as error:
        sys.exit(f"collect_group_qc: {error}")
