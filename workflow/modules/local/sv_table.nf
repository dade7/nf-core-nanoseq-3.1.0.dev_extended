// Merge-aware, Excel-filterable SV table (xlsx + tsv) and the top-event inputs for the IGV report.
// Python standard library only.
process SV_TABLE {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), val(callers), path(vcfs), path(merged), path(annotsv)
    path refgene
    path targets

    output:
    tuple val(meta), path("*.sv_table.xlsx")        , emit: xlsx
    tuple val(meta), path("*.sv_table.tsv")         , emit: tsv
    tuple val(meta), path("*.top_events.*.bedpe"), path("*.top_events.*.rows.json"), path("*.igv_filter.yaml"), path("*.sv_track.bed"), emit: top
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def vcf_list    = vcfs instanceof List ? vcfs : [vcfs]
    def caller_args = [callers, vcf_list].transpose().collect { c, v -> "--caller ${c}=${v}" }.join(' ')
    def merged_arg  = merged.name != 'NO_MERGED' ? "--merged $merged" : ''
    def annot_arg   = annotsv.name != 'NO_ANNOTSV' ? "--annotsv $annotsv" : ''
    def target_arg  = targets.name != 'NO_TARGETS' ? "--targets $targets" : ''
    """
    sv_merge_table.py \\
        --sample ${meta.id} \\
        $caller_args \\
        $merged_arg $annot_arg $target_arg \\
        --refgene $refgene \\
        --weights '${params.sv_rank_weights}' \\
        --top-n ${params.igv_top_n} \\
        --min-callers ${params.igv_min_callers} \\
        --view-flank ${params.igv_flanking} \\
        --groups '${params.igv_groups ?: 'DEL,DUP,INS,INV,TRA'}' \\
        --prefix ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """
}
