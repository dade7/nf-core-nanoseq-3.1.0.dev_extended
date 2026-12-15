// Cut the read sequence around the junction of two-breakpoint SVs (translocations, DEL, DUP, INV) out of the
// supporting-read BAM: left flank / inserted bases / right flank, all reads in the same orientation.
process SV_JUNCTION_READS {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), path(rows_jsons), path(bam), path(bai)

    output:
    tuple val(meta), path("junction"), emit: dir
    path "versions.yml"              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    sv_junction_reads.py \\
        --bam $bam \\
        --rows $rows_jsons \\
        --outdir junction \\
        --classes '${params.sv_consensus_classes ?: 'TRA,DEL,DUP,INV'}' \\
        --flank ${params.sv_consensus_flank ?: 250} \\
        --min-reads ${params.sv_consensus_min_reads ?: 3}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """
}
