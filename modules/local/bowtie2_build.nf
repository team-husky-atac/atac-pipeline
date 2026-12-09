process BOWTIE2_BUILD {
    tag "${prefix}"

    input:
    path fasta
    val prefix

    output:
    path "${prefix}.*.bt2", emit: index

    script:
    """
    if [[ "${fasta}" == *.gz ]]; then
        gunzip -c ${fasta} > ref.fa
    else
        ln -s ${fasta} ref.fa
    fi
    bowtie2-build --threads ${task.cpus} ref.fa ${prefix}
    """
}
