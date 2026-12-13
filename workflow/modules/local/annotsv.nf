// Annotate and rank (ACMG-style) structural variants with AnnotSV; mode "both" = one row per SV (full)
// plus one row per overlapped gene/transcript (split) in a single TSV.
process ANNOTSV {
    tag "$meta.id"
    label 'process_low'

    container "${ params.container_annotsv }"

    input:
    tuple val(meta), path(vcf)
    path annotations_dir

    output:
    tuple val(meta), path("*.annotsv.tsv"), emit: tsv
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    AnnotSV \\
        -SVinputFile $vcf \\
        -outputFile ${meta.id}.annotsv.tsv \\
        -genomeBuild ${params.annotsv_genome_build} \\
        -annotationsDir $annotations_dir \\
        -annotationMode both \\
        -overwrite 1 \\
        $args

    # AnnotSV writes into a dated subfolder (e.g. 20261213_AnnotSV/); copy the result to the task folder
    find . -mindepth 2 -name '${meta.id}.annotsv.tsv' -exec cp {} . \\;

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: \$(AnnotSV -version 2>&1 | grep -io 'annotsv [0-9.]*' | head -n1 | sed 's/[Aa]nnot[Ss][Vv] //' || echo unknown)
    END_VERSIONS
    """
}
