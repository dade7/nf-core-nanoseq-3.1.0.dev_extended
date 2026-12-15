// Consensus (partial order alignment, spoa) of the junction reads of every event, for primer design.
// left flank + inserted bases (if most reads have them) + right flank are built separately, so the junction
// position in the consensus is exact. Writes a FASTA, a TSV with the annotated sequence and a Primer3 input file.
process SV_JUNCTION_CONSENSUS {
    tag "$meta.id"
    label 'process_low'

    container "${ params.container_spoa ?: 'https://depot.galaxyproject.org/singularity/spoa%3A4.1.6--h3be2455_0' }"

    input:
    tuple val(meta), path(junction)

    output:
    tuple val(meta), path("*.junction_consensus.fa")  , emit: fasta
    tuple val(meta), path("*.junction_consensus.tsv") , emit: tsv
    tuple val(meta), path("*.junction_primer3.txt")   , emit: primer3
    path "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args ?: '-l 2'
    """
    cons () { if [ -s "\$1" ]; then spoa $args -r 0 "\$1" | awk '/^>/{next}{printf "%s",\$0}'; fi; }
    meta () { awk -F'\\t' -v k="\$2" '\$1==k{print \$2}' "\$1"; }

    : > ${prefix}.junction_consensus.fa
    : > ${prefix}.junction_primer3.txt
    printf 'event_id\\tsvtype\\treads\\tinsert_reads\\tmedian_homology\\tfirst_side\\tsecond_side\\tjunction_index\\tinsert_len\\tlength\\tnote\\tannotated_consensus\\n' > ${prefix}.junction_consensus.tsv

    if [ -s $junction/events.txt ]; then
    while read -r ev; do
        m=$junction/\$ev.meta.tsv
        n=\$(meta \$m n_reads); ni=\$(meta \$m n_insert_reads)
        L=\$(cons $junction/\$ev.left.fa)
        R=\$(cons $junction/\$ev.right.fa)
        M=""
        if [ "\$ni" -ge 3 ] && [ \$((ni*2)) -ge "\$n" ]; then M=\$(cons $junction/\$ev.mid.fa); fi
        S="\${L}\${M}\${R}"
        j=\${#L}
        note="ok"
        if [ "\$n" -lt 10 ]; then note="low_read_support(<10)"; fi
        if [ -z "\$L" ] || [ -z "\$R" ]; then note="no_consensus"; fi
        echo ">\$ev reads=\$n first=\$(meta \$m first_side) second=\$(meta \$m second_side) junction_after_base=\$j insert=\${#M}" >> ${prefix}.junction_consensus.fa
        echo "\$S" >> ${prefix}.junction_consensus.fa
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\$ev" "\$(meta \$m svtype)" "\$n" "\$ni" "\$(meta \$m median_homology)" \\
            "\$(meta \$m first_side)" "\$(meta \$m second_side)" "\$j" "\${#M}" "\${#S}" "\$note" "\${L}|\$(echo \$M | tr 'A-Z' 'a-z')|\${R}" >> ${prefix}.junction_consensus.tsv
        if [ -n "\$S" ] && [ "\$j" -ge 1 ]; then
            printf 'SEQUENCE_ID=%s\\nSEQUENCE_TEMPLATE=%s\\nSEQUENCE_TARGET=%s,2\\nPRIMER_TASK=generic\\nPRIMER_PRODUCT_SIZE_RANGE=100-400\\nPRIMER_NUM_RETURN=5\\n=\\n' "\$ev" "\$S" "\$((j-1))" >> ${prefix}.junction_primer3.txt
        fi
    done < $junction/events.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spoa: \$(spoa --version 2>&1 | head -n1)
    END_VERSIONS
    """
}
