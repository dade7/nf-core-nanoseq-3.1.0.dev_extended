// Standalone igv-reports HTML files: one for the overall top events (ALL) and one per event class
// (top_DEL, top_INS, top_TRA). Interactive table (same columns as the Excel sheet); a click on a row
// opens the IGV view of both breakpoints (multi-locus for translocations / distant breakpoints) with, from top to
// bottom: refGene (gene names, exons, NM_ IDs), the SV calls of the merged table (coloured features), and the
// supporting reads only (sv_support_bam.py; coverage shows those reads, not the real depth). Above the IGV view a
// split-read view (sv_split_read_svg.py) shows each spanning read as one row across both breakpoints.
process IGV_REPORT {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), path(bedpes), path(rows_jsons), path(filter_yaml), path(sv_track), path(bam), path(bai)
    path refgene_bed
    path refgene_tbi
    path fasta
    path fai
    path cut_bed
    path domains_bed

    output:
    tuple val(meta), path("*.sv_review*.html"), emit: html
    tuple val(meta), path("*.sv_support.bam"), path("*.sv_support.bam.bai"), emit: support_bam
    tuple val(meta), path("fusion_figures/*.svg"), path("*.fusion_summary.tsv"), optional: true, emit: fusion_figures
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def has_cuts  = cut_bed.name != 'NO_CUTS'
    def cut_track = has_cuts ? """{"name": "Cas9 cuts", "url": "$cut_bed", "format": "bed", "delimiter": "\\t", "type": "annotation", "displayMode": "EXPANDED", "order": 2},""" : ''
    def cut_arg   = has_cuts ? "--cuts $cut_bed" : ''
    def dom_arg   = domains_bed.name != 'NO_DOMAINS' ? "--domains $domains_bed" : ''
    def diag_on   = !params.containsKey('sv_reads_diagram') || params.sv_reads_diagram
    def diag_arg  = diag_on ? "--diagrams ${meta.id}.reads_diagram.json" : ''
    """
    # only reads with breakpoint evidence (downsampled if many) go into the HTML -> small files
    sv_support_bam.py \\
        --bam $bam \\
        --rows *.top_events.*.rows.json \\
        --out ${meta.id}.sv_support.bam \\
        --tol ${params.igv_bp_tol ?: 300} \\
        --max-reads ${params.igv_max_reads ?: 50} \\
        --background ${params.igv_bg_reads ?: 0} \\
        --flank ${params.igv_flanking} \\
        --windows-out ${meta.id}.view_windows.json \\
        --bedpes *.top_events.*.bedpe \\
        --bedpe-dir view \\
        ${params.igv_no_crop ? '--no-crop' : ''}

    # split-read view: one row per read, aligned parts coloured per breakpoint, thin line only for read bases that fit neither window
    sv_split_read_svg.py \\
        --bam ${meta.id}.sv_support.bam \\
        --rows *.top_events.*.rows.json \\
        --refgene $refgene_bed \\
        --flank ${params.igv_flanking} \\
        --windows ${meta.id}.view_windows.json \\
        --min-insert ${params.igv_min_insert ?: 5} \\
        $cut_arg \\
        --out ${meta.id}.split_svgs.json

    # supplementary-reads diagram: reads aligned on the junction, grouped by orientation, gene/exon strip, consensus row
    if [ "${diag_on}" = "true" ]; then
        sv_reads_diagram.py \\
            --bam ${meta.id}.sv_support.bam \\
            --rows *.top_events.*.rows.json \\
            --refgene $refgene_bed \\
            --tol ${params.igv_bp_tol ?: 300} \\
            --max-reads ${params.sv_diagram_max_reads ?: 5} \\
            --min-insert ${params.igv_min_insert ?: 5} \\
            --out ${meta.id}.reads_diagram.json
    fi

    # ProteinPaint-style fusion protein figures (gene-fusion-like events): shown in the HTML and written as SVG files
    sv_fusion_figure.py \\
        --rows *.top_events.*.rows.json \\
        --refgene $refgene_bed \\
        --windows ${meta.id}.view_windows.json \\
        $dom_arg \\
        --out-json ${meta.id}.fusion_svgs.json \\
        --outdir fusion_figures \\
        --summary ${meta.id}.fusion_summary.tsv

    # track order in the HTML = order below: genes on top, SV calls, then coverage + reads
    cat > tracks.json <<'EOF'
    [
      {"name": "refGene", "url": "$refgene_bed", "format": "bed", "delimiter": "\\t", "type": "annotation", "displayMode": "EXPANDED", "order": 1},
      $cut_track
      {"name": "SV calls (merged table)", "url": "$sv_track", "format": "bed", "delimiter": "\\t", "type": "annotation", "displayMode": "EXPANDED", "order": 3},
      {"name": "${meta.id}", "url": "${meta.id}.sv_support.bam", "format": "bam", "type": "alignment", "order": 4}
    ]
    EOF

    for bp in view/*.top_events.*.bedpe; do
        g=\${bp##*.top_events.}; g=\${g%.bedpe}
        rows=${meta.id}.top_events.\$g.rows.json
        if [ "\$g" = "ALL" ]; then out=${meta.id}.sv_review.html
        elif [ "\$g" = "FUSION" ]; then out=${meta.id}.sv_review.gene_fusion_like.html
        else out=${meta.id}.sv_review.top_\$g.html; fi
        if [ -s \$bp ]; then
            create_report \$bp \\
                --fasta $fasta \\
                --track-config tracks.json \\
                --flanking ${params.igv_flanking} \\
                --tabulator --merge-overlaps \\
                --filter-config $filter_yaml \\
                --title "${meta.id} - SV review (\$g)" \\
                --output raw.\$g.html \\
                $args
            sv_igv_postprocess.py --html raw.\$g.html --rows \$rows --svgs ${meta.id}.split_svgs.json $diag_arg --fusions ${meta.id}.fusion_svgs.json $cut_arg --out \$out
            rm raw.\$g.html
        else
            echo "<html><body><h3>${meta.id}: no \$g structural variants to show (selection: igv_min_callers=${params.igv_min_callers}, igv_groups)</h3></body></html>" > \$out
        fi
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        igv-reports: \$(create_report --version 2>&1 | head -n1 | sed 's/[^0-9.]*//')
    END_VERSIONS
    """
}
