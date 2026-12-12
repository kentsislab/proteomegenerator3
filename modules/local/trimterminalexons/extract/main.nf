process EXTRACT_FL_READ_ENDS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/../environment.yml"
    container "quay.io/shahlab_singularity/sqanti3:6.0.1"

    input:
    tuple val(meta), path(alignment), path(gtf)
    path fasta
    path fai

    output:
    tuple val(meta), path("*.fl_read_ends.tsv.gz"), emit: fl_ends
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_arg = fasta ? "--fasta ${fasta}" : ''
    """
    extract_fl_read_ends.py \\
        --gtf ${gtf} \\
        --alignment ${alignment} \\
        ${fasta_arg} \\
        --output ${prefix}.fl_read_ends.tsv.gz \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf "transcript_id\\tn_fl\\tn_polya\\tstart_counts\\tend_counts\\tpolya_tes_counts\\n" | gzip -c > ${prefix}.fl_read_ends.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: "3.11.0"
        pysam: "0.22.0"
    END_VERSIONS
    """
}
