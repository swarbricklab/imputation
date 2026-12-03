rule write_run_record:
    input:
        identity=rules.input_run_identity.output.identity,
        tables=[
            rules.write_array_sex_qc.output[0],
            *rules.calibrated_x_check.output,
            metadata_csv,
            *rules.keep_qc_reports.output,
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
