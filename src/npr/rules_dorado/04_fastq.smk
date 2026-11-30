rule fastq_04:
    input:
        bam="transfer/Project_{sample_project}/Data/{sample_id}_{sample_name}.bam",
    output:
        file="transfer/Project_{sample_project}/Data/{sample_id}_{sample_name}.fastq.gz",
    log:
        "log/04_{sample_project}_{sample_id}_{sample_name}.fastq.log",
    conda:
        "envs/align.yaml"
    threads: 16
    shell:
        """
        samtools fastq -@ {threads} {input.bam} -0 {output.file} 2>&1 | tee {log}
        """
