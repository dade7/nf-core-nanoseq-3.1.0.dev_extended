// Circos-style overview (SVG + HTML) of all events of the merged SV table. Python standard library only.
process SV_CIRCOS {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), path(tsv)
    path fai
    path cytoband

    output:
    tuple val(meta), path("*.sv_circos.svg"), path("*.sv_circos.html"), emit: circos
    path "versions.yml"                                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    sv_circos.py \\
        --table $tsv \\
        --fai $fai \\
        ${cytoband.name.startsWith('NO_') ? '' : '--cytoband ' + cytoband} \\
        --sample ${meta.id} \\
        --min-callers ${params.circos_min_callers ?: 1} \\
        --min-link-span ${params.circos_min_link_span ?: 1000000} \\
        --prefix ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """
}
