// Standalone igv-reports HTML for the top events: interactive table (same columns as the Excel sheet),
// click a row -> IGV view of both breakpoints (multi-locus for translocations / distant breakpoints) with
// the supporting reads (BAM slices) and the refGene track (gene names, exons, NM_ transcript IDs).
process IGV_REPORT {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), path(bedpe), path(rows_json), path(filter_yaml), path(bam), path(bai)
    path refgene_bed
    path refgene_tbi
    path fasta
    path fai

    output:
    tuple val(meta), path("*.sv_review.html"), emit: html
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    if [ -s $bedpe ]; then
        create_report $bedpe \\
            --fasta $fasta \\
            --tracks $bam $refgene_bed \\
            --flanking ${params.igv_flanking} \\
            --tabulator --merge-overlaps \\
            --filter-config $filter_yaml \\
            --title "${meta.id} - SV review" \\
            --output raw.html \\
            $args
        sv_igv_postprocess.py --html raw.html --rows $rows_json --out ${meta.id}.sv_review.html
    else
        echo "<html><body><h3>${meta.id}: no structural variants passed the selection (igv_min_callers=${params.igv_min_callers})</h3></body></html>" > ${meta.id}.sv_review.html
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        igv-reports: \$(create_report --version 2>&1 | head -n1 | sed 's/[^0-9.]*//')
    END_VERSIONS
    """
}
