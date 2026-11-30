rule multiqc_10:
    input:
        fqc=expand(
            "transfer/Project_{sample_project}/QC/{sample_id}_{sample_name}_falqoqc.html",
            zip,
            sample_id=sample_ids,
            sample_name=sample_names,
            sample_project=sample_projects,
        ),
        pycoqc=expand(
            "transfer/Project_{sample_project}/QC/{sample_id}_{sample_name}.pycoqc.html",
            zip,
            sample_id=sample_ids,
            sample_name=sample_names,
            sample_project=sample_projects,
        ),
        kraken=expand(
            "transfer/Project_{sample_project}/QC/{sample_id}_{sample_name}_kraken.report",
            zip,
            sample_id=sample_ids,
            sample_name=sample_names,
            sample_project=sample_projects,
        ),
        sampleSheet="reports/SampleSheet.csv",
        modkit=expected_modkit,
        porechop="flags/porechop.done",
    output:
        sampleDict="transfer/Project_{sample_project}/QC/sample_names.tsv",
        qcrep="transfer/Project_{sample_project}/QC/multiqc_report.html",
    conda:
        "envs/align.yaml"
    params:
        pdir=lambda wildcards: f"transfer/Project_{wildcards.sample_project}",
        odir=lambda wildcards: f"transfer/Project_{wildcards.sample_project}/QC",
    shell:
        """
        # convert SampleSheet to sampleDict for multiqc convenience
        awk 'BEGIN{{FS=",";OFS="\t"}} !/Data/ {{print $2"_"$3, $2, $3}}' {input.sampleSheet} >{output.sampleDict}
        multiqc \
            --sample-names {output.sampleDict} \
            -o {params.odir} {params.pdir}
        """
