// UCSC refGene table -> bgzipped + tabix-indexed BED12 (gene name + NM_ id, exons) for the IGV tracks.
process REFGENE_PREP {
    label 'process_single'

    container "${ params.container_igvreports }"

    input:
    path refgene

    output:
    path "refGene.bed.gz"    , emit: bed
    path "refGene.bed.gz.tbi", emit: tbi
    path "versions.yml"      , emit: versions

    script:
    """
    # bed12 v2: names without whitespace
    refgene_to_bed12.py --refgene $refgene --out refGene

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pysam: \$(python3 -c 'import pysam; print(pysam.__version__)')
    END_VERSIONS
    """
}
