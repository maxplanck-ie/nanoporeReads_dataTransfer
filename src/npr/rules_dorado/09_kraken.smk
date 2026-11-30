rule kraken_09:
    input:
        fastq="transfer/Project_{sample_project}/Data/{sample_id}_{sample_name}.fastq.gz",
    output:
        report="transfer/Project_{sample_project}/QC/{sample_id}_{sample_name}_kraken.report",
    log:
        "log/{sample_project}_{sample_id}_{sample_name}_kraken.log",
    benchmark:
        "benchmarks/{sample_project}_{sample_id}_{sample_name}_kraken.tsv"
    conda:
        "envs/align.yaml"
    threads: 20
    params:
        db=config["kraken"]["db"],
    shell:
        """
        kraken2 -db {params.db} --threads {threads} --output - --report {output.report} {input.fastq} {log} 2>&1
        """
