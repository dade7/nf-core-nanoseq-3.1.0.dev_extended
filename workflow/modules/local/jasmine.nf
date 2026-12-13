// Merge the SV calls of several callers (one VCF per caller, one sample) with Jasmine.
// Each caller VCF is one "sample" to Jasmine; SUPP_VEC / IDLIST in the output tell which callers
// support a merged call (default: no --allow_intrasample, so calls of the same caller are not collapsed).
process JASMINE_MERGE {
    tag "$meta.id"
    label 'process_low'

    container "${ params.container_jasmine }"

    input:
    tuple val(meta), val(callers), path(vcfs)

    output:
    tuple val(meta), val(callers), path("*.jasmine.vcf"), emit: vcf
    path "versions.yml"                                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def vcf_list  = vcfs instanceof List ? vcfs : [vcfs]
    def file_list = vcf_list.collect { it.toString() }.join('\\n')
    """
    printf '${file_list}\\n' > filelist.txt

    jasmine \\
        file_list=filelist.txt \\
        out_file=${meta.id}.jasmine.vcf \\
        threads=$task.cpus \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jasminesv: \$(jasmine --version 2>&1 | grep -io 'version [0-9.]*' | head -n1 | sed 's/[Vv]ersion //' || echo unknown)
    END_VERSIONS
    """
}
