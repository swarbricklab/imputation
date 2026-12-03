rule write_run_record:
    input:
        identity=rules.input_run_identity.output.identity,
        tables=[
            rules.write_array_sex_qc.output[0],
            *rules.calibrated_x_check.output,
            metadata_csv,
            # PLINK's log holds the host, the times and the seed, so it is kept
            # with the reports but left out of the record.
            *[
                p
                for p in rules.keep_qc_reports.output
                if p != rules.keep_qc_reports.output.sexcheck_log
            ],
        ],
        boundary=[final / ("post_qc." + ext) for ext in ("psam", "pvar", "pgen")]
        + [final / "unrelated_sample_ids.txt"],
    output:
        record_home / "run.json",
    params:
        mode="finish",
        commit=module_revision(),
    script:
        "../scripts/run_record.py"
