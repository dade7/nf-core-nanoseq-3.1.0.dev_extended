// Translocations / breakends: make the callers comparable before the Jasmine merge.
// Jasmine merges only records with the same chromosome pair (in the order of the record), type and strand label. The callers differ in
// all three: sniffles2 / Severus describe the orientation differently, dysgu / DeBreak write none, and the same junction is reported
// from either end. This step writes every junction from the lower chromosome, gives all callers the same orientation label (STRANDS)
// and takes the orientation of dysgu / DeBreak records from close oriented calls of other callers (ambiguous ones stay unoriented,
// so the two junctions of a balanced translocation remain two events). IDs never change.
// Python standard library only; runs in the igv-reports container (python3), like SV_PREPARE_VCF.
process SV_TRA_ORIENT {
    tag "$meta.id"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), val(callers), path(vcfs)

    output:
    tuple val(meta), val(callers), path("oriented/*.prepared.vcf"), emit: vcf
    path "versions.yml"                                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def vcf_list = vcfs instanceof List ? vcfs : [vcfs]
    def in_files = vcf_list.collect { it.toString() }.join(' ')
    """
    sv_tra_orient.py --out-dir oriented $args $in_files

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """
}
