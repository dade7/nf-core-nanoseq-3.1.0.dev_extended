// Give every record of a caller VCF an ID "<caller>:<n>", write plain VCF (needed by Jasmine).
// Python standard library only; runs in the igv-reports container (python3).
process SV_PREPARE_VCF {
    tag "$meta.id:$caller"
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    tuple val(meta), val(caller), path(vcf)

    output:
    tuple val(meta), val(caller), path("*.prepared.vcf"), emit: vcf
    path "versions.yml"                                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def pass_only = params.sv_pass_only ? '--pass-only' : ''
    """
    # prepare_vcf v3 (dysgu TRA partner from CHR2_POS): drops calls with coordinates outside the contig (changes the task hash -> forces a rerun with -resume)
    sv_prepare_vcf.py --vcf $vcf --caller $caller --out ${meta.id}.${caller}.prepared.vcf $pass_only

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """
}
