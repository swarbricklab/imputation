"""Tests of workflow/scripts/update_psam.py on made-up PSAM and ancestry tables.

The script reads every column as text. The rule it replaced read both tables
with pandas' type guessing, which is kept here as previous_code() so that
each test can state where the two agree and where they differ. Ids without a
leading zero give the same bytes as before. Ids with one keep it.
"""

import pandas as pd
import pytest

from conftest import load_script

update_psam = load_script("update_psam")

PSAM_HEADER = ["#FID", "IID", "PAT", "MAT", "SEX", "Provided_Ancestry"]
CHECK_HEADER = ["#FID", "IID", "Provided_Ancestry", "PCA_Assignment", "UPDATE/REMOVE/KEEP"]


def write(path, header, rows):
    path.write_text("".join("\t".join(row) + "\n" for row in [header] + rows))
    return path


def psam(tmp_path, ids, sex=None):
    sex = sex or ["2"] * len(ids)
    rows = [["0", iid, "0", "0", s, "NONE"] for iid, s in zip(ids, sex)]
    return write(tmp_path / "in.psam", PSAM_HEADER, rows)


def check(tmp_path, updates):
    """updates: (IID, PCA_Assignment) pairs, each marked UPDATE."""
    rows = [["0", iid, "NONE", group, "UPDATE"] for iid, group in updates]
    return write(tmp_path / "ancestry_update_remove.tsv", CHECK_HEADER, rows)


def run(psam_path, check_path, tmp_path):
    out = tmp_path / "updated.psam"
    update_psam.update_ancestry(str(psam_path), str(check_path), str(out))
    return out.read_text()


def previous_code(psam_path, check_path, tmp_path):
    """The run block of rule update_psam before this script, unchanged."""
    ancestry_check = pd.read_csv(check_path, sep="\t")
    psam_df_local = pd.read_csv(psam_path, sep="\t")
    ancestry_updates = ancestry_check[ancestry_check["UPDATE/REMOVE/KEEP"] == "UPDATE"]
    updated_psam = psam_df_local.merge(
        ancestry_updates[["IID", "PCA_Assignment"]], on="IID", how="left"
    )
    updated_psam["Provided_Ancestry"] = updated_psam["PCA_Assignment"].combine_first(
        updated_psam["Provided_Ancestry"]
    )
    updated_psam.drop(columns=["PCA_Assignment"], inplace=True)
    out = tmp_path / "previous.psam"
    updated_psam.to_csv(out, sep="\t", na_rep="NA", index=False)
    return out.read_text()


def column(text, name):
    lines = [line.split("\t") for line in text.splitlines()]
    i = lines[0].index(name)
    return [row[i] for row in lines[1:]]


# Ids as a real cohort has them: letters and digits, every array updated
# (the QC input's ancestry is NONE, so every array is a mismatch), or all
# digits without a leading zero, or a mix where only some arrays change.
@pytest.mark.parametrize(
    "ids, updates",
    [
        (["S_101", "S_102", "T_7"], [("S_101", "EUR"), ("S_102", "EAS"), ("T_7", "EUR")]),
        (["101", "102N", "AB_3", "CD_44"], [(i, "EUR") for i in ["101", "102N", "AB_3", "CD_44"]]),
        (["101", "102", "205"], [("101", "EUR"), ("205", "AFR")]),
        (["101", "102", "205"], []),
        (["S_101", "S_102"], [("S_102", "SAS")]),
    ],
    ids=["text ids", "mixed ids", "digit ids", "digit ids, no update", "one update"],
)
def test_same_bytes_as_before_for_ids_without_a_leading_zero(tmp_path, ids, updates):
    p, c = psam(tmp_path, ids), check(tmp_path, updates)
    assert run(p, c, tmp_path) == previous_code(p, c, tmp_path)


def test_leading_zeros_are_kept(tmp_path):
    p = psam(tmp_path, ["007", "010", "100"])
    c = check(tmp_path, [("007", "EUR"), ("010", "EAS"), ("100", "EUR")])
    out = run(p, c, tmp_path)
    assert column(out, "IID") == ["007", "010", "100"]
    assert column(out, "Provided_Ancestry") == ["EUR", "EAS", "EUR"]
    # The fault the script fixes: the previous code wrote 7 and 10
    assert column(previous_code(p, c, tmp_path), "IID") == ["7", "10", "100"]


def test_digit_ids_updated_in_a_cohort_with_text_ids(tmp_path):
    # The previous code read the PSAM's ids as text and the updated ids as
    # numbers, and pandas refused to merge the two
    p = psam(tmp_path, ["101", "S_102"])
    c = check(tmp_path, [("101", "EUR")])
    out = run(p, c, tmp_path)
    assert column(out, "IID") == ["101", "S_102"]
    assert column(out, "Provided_Ancestry") == ["EUR", "NONE"]
    with pytest.raises(ValueError):
        previous_code(p, c, tmp_path)


def test_only_marked_arrays_change_and_rows_keep_their_order(tmp_path):
    p = psam(tmp_path, ["S_3", "S_1", "S_2"])
    rows = [
        ["0", "S_1", "NONE", "AFR", "UPDATE"],
        ["0", "S_2", "NONE", "EAS", "KEEP"],
    ]
    c = write(tmp_path / "check.tsv", CHECK_HEADER, rows)
    out = run(p, c, tmp_path)
    assert column(out, "IID") == ["S_3", "S_1", "S_2"]
    assert column(out, "Provided_Ancestry") == ["NONE", "AFR", "NONE"]


def test_header_only_check_copies_the_psam(tmp_path):
    p = psam(tmp_path, ["007", "S_2"])
    c = check(tmp_path, [])
    assert run(p, c, tmp_path) == p.read_text()


def test_missing_sex_stays_as_plink_wrote_it(tmp_path):
    p = psam(tmp_path, ["S_1", "S_2", "S_3"], sex=["1", "NA", "2"])
    c = check(tmp_path, [("S_1", "EUR"), ("S_2", "EUR"), ("S_3", "EUR")])
    assert column(run(p, c, tmp_path), "SEX") == ["1", "NA", "2"]
    # The previous code read the column as numbers with a gap
    assert column(previous_code(p, c, tmp_path), "SEX") == ["1.0", "NA", "2.0"]
