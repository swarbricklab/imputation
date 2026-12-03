"""Tests of workflow/scripts/collect_group_qc.py and write_qc_tables.py on the
made-up files of one ancestry group.

Sixteen probe sets P01 to P16 enter the group. Each meets one fate:

| Probe set | Fate |
|---|---|
| P01 | more than two alleles: subset_plink_by_ancestry removes it |
| P02 | CrossMap cannot lift it (its .unmap file says Unmap) |
| P03 | sort_bed removes it |
| P04 | GenotypeHarmonizer finds no reference variant at its position |
| P05, P06 | two probe sets of one reference variant, both renamed 1:500:G:A; the site filter keeps P05 and removes P06 as a second record at the position |
| P07 | an A/T probe set, renamed rs7 and then excluded by GenotypeHarmonizer |
| P08 | kept under its own id and phased |
| P09 | on chromosome 23: plink_to_vcf removes it |
| P10 | the reference check removes it |
| P11 | fails the missingness test |
| P12 | REF N, which the site filter removes after its tests |
| P13, P14 | two probe sets at one position with other alleles; P13 is kept and phased, P14 removed |
| P15 | passes the filter on chromosome 2, which the run does not phase |
| P16 | renamed 1:1600:T:C, passes the filter, and Eagle drops it |

Each negative control changes one file so that the files no longer fit
together, and the collector must stop.
"""

import gzip

import pytest

from conftest import REPO, load_script

collect_group_qc = load_script("collect_group_qc")
write_qc_tables = load_script("write_qc_tables")
check_qc_tables = load_script("check_qc_tables")

DICTIONARY = REPO / "workflow" / "schemas" / "qc_columns.tsv"

POST_QC = [
    ("1", "100", "P01", "A", "C,G"),
    ("1", "200", "P02", "A", "G"),
    ("1", "300", "P03", "A", "G"),
    ("1", "400", "P04", "C", "T"),
    ("1", "500", "P05", "G", "A"),
    ("1", "500", "P06", "G", "A"),
    ("1", "700", "P07", "A", "T"),
    ("1", "800", "P08", "C", "T"),
    ("1", "1000", "P10", "G", "A"),
    ("1", "1100", "P11", "C", "T"),
    ("1", "1200", "P12", "N", "A"),
    ("1", "1300", "P13", "C", "T"),
    ("1", "1300", "P14", "C", "G"),
    ("1", "1600", "P16", "T", "C"),
    ("2", "1500", "P15", "A", "G"),
    ("23", "900", "P09", "A", "G"),
]
# The records GenotypeHarmonizer writes, with the ids it gives them
HARMONIZED = {
    "P05": "1:500:G:A",
    "P06": "1:500:G:A",
    "P08": "P08",
    "P10": "P10",
    "P11": "P11",
    "P12": "P12",
    "P13": "P13",
    "P14": "P14",
    "P16": "1:1600:T:C",
    "P15": "P15",
    "P09": "P09",
}
PASS = "PASS"
# The values of the records the site filter reads: HWE, MAF, AC, AN, NS and
# the FILTER column of the soft-filtered stream
VALUES = {
    "P05": ("1", "0.25", "2", "8", "6", PASS),
    "P06": ("1", "0.25", "2", "8", "6", PASS),
    "P08": ("0.5", "0.5", "4", "8", "6", PASS),
    "P11": ("1", "0.333333", "2", "6", "4", "fail_missing"),
    "P12": ("1", "0.25", "2", "8", "6", PASS),
    "P13": ("1", "0.25", "2", "8", "6", PASS),
    "P14": ("1", "0.125", "1", "8", "6", PASS),
    "P16": ("1", "0.25", "2", "8", "6", PASS),
    "P15": ("1", "0.25", "2", "8", "6", PASS),
}
FILTERED = ["P05", "P08", "P13", "P16", "P15"]
OFFERED = ["P05", "P08", "P13", "P16"]
PHASED = ["P05", "P08", "P13"]
SAMPLES = ["A_1", "B2", "C3"]


def tsv(path, rows):
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    return str(path)


def record(probe):
    chrom, pos, _, ref, alt = next(r for r in POST_QC if r[2] == probe)
    return (chrom, pos, HARMONIZED[probe], ref, alt)


def vcf(path, probes, samples=SAMPLES):
    lines = ["##fileformat=VCFv4.2", "\t".join(["#CHROM", "POS", "ID", "REF", "ALT"])]
    lines[1] += "\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
    for p in probes:
        lines.append("\t".join(record(p)) + "\t.\t.\t.\tGT" + "\t0|1" * len(samples))
    with gzip.open(path, "wt") as handle:
        handle.write("\n".join(lines) + "\n")
    return str(path)


def group_files(tmp_path, change=None, samples=SAMPLES):
    """Write the group's files; change(name, rows) may edit a table's rows."""
    change = change or (lambda name, rows: rows)
    d = tmp_path
    files = {}

    def table(name, rows):
        files[name] = tsv(d / name, change(name, rows))

    pvar = ["##fileformat=PVARv1.0", "#CHROM\tPOS\tID\tREF\tALT"]
    (d / "post_qc.pvar").write_text(
        "\n".join(pvar + ["\t".join(r) for r in POST_QC]) + "\n"
    )
    files["post_qc_pvar"] = str(d / "post_qc.pvar")
    subset = [r for r in POST_QC if r[2] != "P01"]
    table(
        "subset_pvar",
        [["#CHROM", "POS", "ID", "REF", "ALT"]] + [list(r) for r in subset],
    )
    lifted = [r for r in subset if r[2] != "P02"]
    table("crossmap_bim", [[r[0], r[2], "0", r[1], r[4], r[3]] for r in lifted])
    table("crossmap_unmap", [["1", "200", "201", "P02", "A", "G", "Unmap"]])
    kept = [r for r in lifted if r[2] != "P03"]
    table("sorted_bim", [[r[0], r[2], "0", r[1], r[4], r[3]] for r in kept])
    table(
        "harmonized_bim",
        [
            [record(p)[0], HARMONIZED[p], "0", record(p)[1], "T", "C"]
            for p in HARMONIZED
        ],
    )
    table(
        "id_updates",
        [
            ["chr", "pos", "originalId", "newId"],
            ["1", "500", "P05", "1:500:G:A"],
            ["1", "500", "P06", "1:500:G:A"],
            ["1", "700", "P07", "rs7"],
            ["1", "1600", "P16", "1:1600:T:C"],
        ],
    )
    table(
        "snp_log",
        [
            ["chr", "pos", "id", "alleles", "action", "message"],
            [
                "1",
                "400",
                "P04",
                "C\\T",
                "Excluded",
                "No variants at this position in reference",
            ],
            ["1", "500", "1:500:G:A", "A\\G", "Swapped", ""],
            [
                "1",
                "700",
                "rs7",
                "A\\T",
                "Excluded",
                "Not enough non A/T or non G/C in LD",
            ],
        ],
    )
    autosomal = [p for p in HARMONIZED if p != "P09"]
    table("harmonised_sites", [list(record(p)) for p in autosomal])
    read = [p for p in autosomal if p != "P10"]
    table("filter_values", [list(record(p)) + list(VALUES[p]) for p in read])
    table(
        "filter_group",
        [
            ["n_arrays", "6"],
            ["n_unrelated_arrays", "4"],
            ["unrelated_stats_status", "computed"],
        ],
    )
    table("filtered_sites", [list(record(p)) for p in FILTERED])
    files["split_vcfs"] = [
        vcf(d / "split_1.vcf.gz", change("offered", OFFERED), samples)
    ]
    files["split_csis"] = [str(d / "split_1.vcf.gz.csi")]
    files["phased_vcfs"] = [
        vcf(d / "phased_1.vcf.gz", change("phased", PHASED), samples)
    ]
    counts = {
        "harmonised_csi": len(autosomal),
        "fixref_csi": len(read),
        "filtered_csi": len(FILTERED),
        "het_filtered_csi": len(FILTERED),
        files["split_csis"][0]: len(OFFERED),
    }
    counts = change("counts", counts)
    for name in ("harmonised_csi", "fixref_csi", "filtered_csi", "het_filtered_csi"):
        files[name] = name
    return files, lambda path: counts[path]


def collect(tmp_path, change=None, group="EUR", samples=SAMPLES):
    files, csi = group_files(tmp_path, change, samples)
    return collect_group_qc.collect(
        files, group, [1], {"1": "chr1", "2": "chr2"}, {"A_1": "A-1"}, csi
    )


def column(rows, name):
    i = collect_group_qc.PROBE_COLUMNS.index(name)
    return {r[0]: r[i] for r in rows}


def test_every_probe_set_has_one_fate(tmp_path):
    removed, probes, samples, funnel = collect(tmp_path)
    assert {r[0]: (r[2], r[3]) for r in removed} == {
        "P01": ("subset_plink_by_ancestry", ""),
        "P02": ("crossmap", "Unmap"),
        "P03": ("sort_bed", ""),
        "P04": ("harmonize_hg38", "No variants at this position in reference"),
        "P07": ("harmonize_hg38", "Not enough non A/T or non G/C in LD"),
        "P09": ("plink_to_vcf", ""),
        "P10": ("vcf_fixref_hg38", ""),
    }
    assert len(removed) + len(probes) == len(POST_QC)
    assert column(probes, "removed_by") == {
        "P05": "",
        "P06": "duplicate_position",
        "P08": "",
        "P11": "tests",
        "P12": "ref_allele",
        "P13": "",
        "P14": "duplicate_position",
        "P15": "",
        "P16": "",
    }
    assert column(probes, "phasing_outcome") == {
        "P05": "phased",
        "P06": "",
        "P08": "phased",
        "P11": "",
        "P12": "",
        "P13": "phased",
        "P14": "",
        "P15": "chromosome_not_in_run",
        "P16": "dropped_by_phaser",
    }
    assert column(probes, "phasing_input_row")["P16"] == 4
    assert column(probes, "phasing_output_row")["P13"] == 3
    assert column(probes, "passes_missing")["P11"] == "false"
    assert column(probes, "passes_hwe")["P11"] == "true"


def test_the_record_and_values_are_those_the_filter_read(tmp_path):
    _, probes, _, _ = collect(tmp_path)
    p11 = dict(
        zip(collect_group_qc.PROBE_COLUMNS, next(r for r in probes if r[0] == "P11"))
    )
    assert p11["chrom"] == "chr1" and p11["pos"] == "1100"
    assert (p11["ref"], p11["alt"], p11["vcf_id_raw"]) == ("C", "T", "P11")
    assert p11["share_minor_allele_unrelated"] == "0.333333"
    assert p11["n_called_alleles_unrelated"] == "6"
    # NS of 4 over 6 arrays: 2 arrays have no call
    assert p11["n_arrays_missing"] == "2"
    assert float(p11["share_arrays_missing"]) == pytest.approx(2 / 6)
    p16 = dict(
        zip(collect_group_qc.PROBE_COLUMNS, next(r for r in probes if r[0] == "P16"))
    )
    # The reference panel's id is kept beside the probe set id it maps back to
    assert p16["vcf_id_raw"] == "1:1600:T:C"


def test_samples_and_funnel(tmp_path):
    _, _, samples, funnel = collect(tmp_path)
    # The PLINK-safe name maps back to the array id; a name the map lacks stays
    assert samples == [["A-1", "EUR", "1"], ["B2", "EUR", "2"], ["C3", "EUR", "3"]]
    assert funnel == [
        ["subset_plink_by_ancestry", "EUR", "16", "15"],
        ["crossmap", "EUR", "15", "14"],
        ["sort_bed", "EUR", "14", "13"],
        ["harmonize_hg38", "EUR", "13", "11"],
        ["plink_to_vcf", "EUR", "11", "10"],
        ["vcf_fixref_hg38", "EUR", "10", "9"],
        ["filter_preimpute_vcf", "EUR", "9", "5"],
        ["het_filter", "EUR", "5", "5"],
        ["split_by_chr", "EUR", "5", "4"],
        ["eagle_prephasing", "EUR", "4", "3"],
    ]


def test_a_group_without_statistics_leaves_two_tests_empty(tmp_path):
    def no_stats(name, rows):
        if name == "filter_group":
            return [["n_arrays", "6"], ["n_unrelated_arrays", "1"]] + [
                ["unrelated_stats_status", "too_few_unrelated_arrays"]
            ]
        if name == "filter_values":
            return [r[:5] + [".", ".", ".", ".", r[9], r[10]] for r in rows]
        return rows

    _, probes, _, _ = collect(tmp_path, no_stats)
    assert set(column(probes, "passes_hwe").values()) == {""}
    assert set(column(probes, "passes_maf").values()) == {""}
    assert set(column(probes, "hwe_pvalue_unrelated").values()) == {""}
    assert column(probes, "passes_missing")["P11"] == "false"


# Negative controls: each must stop the collector


def output_holds_a_failed_record(name, rows):
    if name == "filtered_sites":
        return rows[:2] + [list(record("P11"))] + rows[2:]
    return rows


def eagle_writes_a_record_not_offered(name, rows):
    return ["P05", "P11"] if name == "phased" else rows


def split_file_lacks_a_kept_record(name, rows):
    return ["P05", "P08", "P13"] if name == "offered" else rows


def a_record_vanishes_without_reason(name, rows):
    if name == "filtered_sites":
        return [r for r in rows if r[2] != "P08"]
    if name in ("offered", "phased"):
        return [p for p in rows if p != "P08"]
    if name == "counts":
        rows = dict(rows)
        rows["filtered_csi"] -= 1
        rows["het_filtered_csi"] -= 1
        rows[next(k for k in rows if k.endswith(".csi"))] -= 1
    return rows


def an_id_maps_to_no_probe_set(name, rows):
    if name == "harmonized_bim":
        rows = [list(r) for r in rows]
        rows[2][1] = "X99"
    return rows


def an_index_disagrees(name, rows):
    if name == "counts":
        rows = dict(rows)
        rows["fixref_csi"] += 1
    return rows


@pytest.mark.parametrize(
    "change",
    [
        output_holds_a_failed_record,
        eagle_writes_a_record_not_offered,
        split_file_lacks_a_kept_record,
        a_record_vanishes_without_reason,
        an_id_maps_to_no_probe_set,
        an_index_disagrees,
    ],
)
def test_files_that_do_not_fit_stop_the_collector(tmp_path, change):
    with pytest.raises(collect_group_qc.CollectError):
        collect(tmp_path, change)


def test_another_sample_order_from_eagle_stops_the_collector(tmp_path):
    files, csi = group_files(tmp_path)
    files["phased_vcfs"] = [vcf(tmp_path / "phased_1.vcf.gz", PHASED, SAMPLES[::-1])]
    with pytest.raises(collect_group_qc.CollectError, match="sample order"):
        collect_group_qc.collect(files, "EUR", [1], {}, {}, csi)


def test_filter_outcome_names_each_later_step():
    records = [
        ("1", "10", "a", "A", "G"),
        ("1", "20", "b", "A", "."),
        ("1", "30", "c", "C", "T,G"),
        ("1", "40", "d", "C", "T"),
        ("1", "40", "e", "C", "A"),
    ]
    outcomes = collect_group_qc.filter_outcome(records, [PASS] * 5, [records[0]], True)
    assert [o[2] for o in outcomes] == [
        "",
        "missing_alt",
        "allele_count",
        "shared_position",
        "shared_position",
    ]
    # Negative control: a skipped test marked failed
    with pytest.raises(collect_group_qc.CollectError, match="skipped"):
        collect_group_qc.filter_outcome(records[:1], ["fail_hwe"], [], False)


# write_qc_tables.py


def pieces(tmp_path, groups=("EUR", "AFR"), same_arrays=False):
    """Each group's pieces as collect_group_qc writes them, each group with
    its own arrays unless same_arrays."""
    paths = {"funnel": [], "minimac": [], "probes": [], "removed": [], "samples": []}
    for group in groups:
        folder = tmp_path / group
        folder.mkdir(parents=True)
        arrays = SAMPLES if same_arrays else [f"{group}_{i}" for i in (1, 2, 3)]
        removed, probes, samples, funnel = collect(folder, group=group, samples=arrays)
        by_id = collect_group_qc.by_id
        paths["removed"].append(tsv(folder / "removed.tsv", by_id(removed)))
        paths["probes"].append(
            tsv(folder / "probes.tsv", [list(map(str, r)) for r in by_id(probes)])
        )
        paths["samples"].append(tsv(folder / "samples.tsv", by_id(samples)))
        paths["funnel"].append(tsv(folder / "funnel.tsv", funnel))
        (folder / "minimac.txt").write_text("40\n")
        paths["minimac"].append(str(folder / "minimac.txt"))
    paths["merged_steps"] = tsv(
        tmp_path / "merged.tsv",
        [
            ["reinsert_XY", "all", "80", "82"],
            ["filter_maf_r2", "all", "82", "30"],
            ["filter_exons_indels", "all", "30", "12"],
            ["rename_chromosomes", "all", "12", "12"],
        ],
    )
    paths["dictionary"] = str(DICTIONARY)
    return paths


def outputs(tmp_path):
    names = {
        "site_funnel": "site_funnel.imputation.tsv",
        "probeset_groups": "probeset_groups.imputation.tsv.gz",
        "removed": "probeset_groups.imputation.removed.tsv.gz",
        "arrays_phasing": "arrays.imputation.phasing.tsv",
    }
    return {k: str(tmp_path / "qc" / v) for k, v in names.items()}


def test_tables_pass_the_check_and_are_in_key_order(tmp_path):
    out = outputs(tmp_path)
    assert write_qc_tables.write_tables(pieces(tmp_path), out) == []
    funnel = [line.split("\t") for line in open(out["site_funnel"]).read().splitlines()]
    assert funnel[0] == write_qc_tables.FUNNEL_TABLE_COLUMNS
    assert ["minimac_imputation", "AFR", "11", "3", "40"] in funnel
    assert ["reinsert_XY", "all", "12", "80", "82"] in funnel
    assert len(funnel) == 1 + 2 * 11 + 4
    with gzip.open(out["probeset_groups"], "rt") as handle:
        keys = [line.split("\t")[:2] for line in handle.read().splitlines()[1:]]
    assert keys[:2] == [["P05", "AFR"], ["P05", "EUR"]]
    assert len(keys) == 2 * 9


def test_the_tables_are_the_same_bytes_on_a_second_run(tmp_path):
    first = outputs(tmp_path / "first")
    second = outputs(tmp_path / "second")
    write_qc_tables.write_tables(pieces(tmp_path / "a"), first)
    write_qc_tables.write_tables(pieces(tmp_path / "b"), second)
    for name in first:
        assert open(first[name], "rb").read() == open(second[name], "rb").read()


def test_a_group_outside_the_dictionary_fails_the_check(tmp_path):
    # Negative control: the group word must be one the dictionary lists
    out = outputs(tmp_path)
    faults = write_qc_tables.write_tables(pieces(tmp_path, ("EUR", "OTHER")), out)
    assert any("ancestry_group must hold" in f for f in faults)


def test_an_array_in_two_groups_fails_the_check(tmp_path):
    # Negative control: an array id is the key of the phasing sample table
    out = outputs(tmp_path)
    faults = write_qc_tables.write_tables(pieces(tmp_path, same_arrays=True), out)
    assert any(
        "arrays.imputation.phasing.tsv: no key may be written on two rows" in f
        for f in faults
    )
