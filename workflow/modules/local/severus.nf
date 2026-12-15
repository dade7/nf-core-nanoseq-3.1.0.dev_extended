// Description:
// Runs the SV caller Severus (https://github.com/KolmogorovLab/Severus) in tumor-only mode on the aligned reads
// of one sample and emits all_SVs/severus_all.vcf. Intended to be merged with the other callers (Jasmine).
// Optional: params.severus_vntr_bed (VNTR BED recommended by the Severus authors, see its repository).

process SEVERUS {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::severus=1.7"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/severus:1.7--pyhdfd78af_0' :
        'quay.io/biocontainers/severus:1.7--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(sizes), val(is_transcripts), path(input), path(index)
    path(fasta)

    output:
    tuple val(meta), path("*_severus/all_SVs/severus_all.vcf"), emit: sv_calls
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    severus \\
        --target-bam ${input} \\
        --out-dir ${meta.id}_severus \\
        -t $task.cpus \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        severus: \$(severus --version 2>&1 | head -n 1 | sed 's/^[^0-9]*//')
    END_VERSIONS
    """
}
