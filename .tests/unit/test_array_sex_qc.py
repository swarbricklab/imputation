from itertools import product

from write_array_sex_qc import write_array_sex_qc


def test_nine_call_pairs_and_one_removed_array(tmp_path):
    psam, mapping, checks, result = (tmp_path / n for n in ("psam", "map", "check", "out"))
    pairs = list(product("012", repeat=2))
    ids = [f"{i:02d}" for i in range(10)]
    psam.write_text("#FID\tIID\tSEX\n" + "".join(f"0\t{i}\t{s}\n" for i, s in reversed(list(zip(ids, [p[0] for p in pairs] + ["0"])))))
    mapping.write_text("".join(f"array-{i}\t{i}\n" for i in ids))
    checks.write_text("FID IID PEDSEX SNPSEX STATUS F\n" + "".join(f"0 {i} {a} {b} PROBLEM 0.25\n" for i,(a,b) in zip(ids, pairs)))
    excluded = tmp_path / "removed"
    excluded.write_text("#FID\tIID\n" + "".join(f"0\t{i}\n" for i in ids[:-1]))
    write_array_sex_qc(psam, mapping, checks, excluded, result)
    rows = [line.split("\t") for line in result.read_text().splitlines()[1:]]
    assert [row[0] for row in rows] == [f"array-{i}" for i in ids]
    assert [row[3] for row in rows[:-1]] == ["" if "0" in pair else str(pair[0] != pair[1]).lower() for pair in pairs]
    assert rows[-1][1:] == ["", "", "", "removed_by_missingness"]
    # An unexplained gap is an inconsistent report.
    import pytest

    excluded.write_text(psam.read_text())
    with pytest.raises(ValueError, match="must agree"):
        write_array_sex_qc(psam, mapping, checks, excluded, result)
