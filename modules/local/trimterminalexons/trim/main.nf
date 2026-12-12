process TRIM_GTF_TERMINAL_EXONS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/../environment.yml"
    container "quay.io/shahlab_singularity/sqanti3:6.0.1"

    input:
    tuple val(meta), path(gtf), path(fl_ends, stageAs: 'fl_ends_??/*')
    path fasta
    path fai

    output:
    tuple val(meta), path("*.trimmed.gtf"), emit: gtf
    tuple val(meta), path("*.trim_terminal_exons.tsv"), emit: report
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_arg = fasta ? "--fasta ${fasta}" : ''
    """
    trim_gtf_terminal_exons.py \\
        --gtf ${gtf} \\
        --fl-ends ${fl_ends} \\
        ${fasta_arg} \\
        --output-gtf ${prefix}.trimmed.gtf \\
        --output-tsv ${prefix}.trim_terminal_exons.tsv \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
        numpy: \$(python3 -c "import numpy; print(numpy.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cp ${gtf} ${prefix}.trimmed.gtf
    touch ${prefix}.trim_terminal_exons.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: "3.11.0"
        pysam: "0.22.0"
        numpy: "1.26.0"
    END_VERSIONS
    """
}
