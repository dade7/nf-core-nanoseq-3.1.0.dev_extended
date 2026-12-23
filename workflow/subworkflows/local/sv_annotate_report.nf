/*
 * Structural variant post-processing for lab review
 *   1. give every caller record a unique ID (SV_PREPARE_VCF)
 *   2. merge the callers with Jasmine (only when > 1 caller was run; SV_TRA_ORIENT harmonises the translocation orientation first)
 *   3. annotate / rank with AnnotSV (optional)
 *   4. build the Excel-filterable table (num_callers, callers, per-caller metrics, refGene breakpoint genes,
 *      target overlap, AnnotSV columns, score)
 *   5. build the igv-reports HTML for the top events
 *   6. junction consensus (spoa) of the breakpoint reads for primer design (optional)
 */

include { SV_PREPARE_VCF   } from '../../modules/local/sv_prepare_vcf'
include { SV_TRA_ORIENT   } from '../../modules/local/sv_tra_orient'
include { JASMINE_MERGE    } from '../../modules/local/jasmine'
include { ANNOTSV_INSTALL  } from '../../modules/local/annotsv_install'
include { ANNOTSV          } from '../../modules/local/annotsv'
include { REFGENE_PREP     } from '../../modules/local/refgene_prep'
include { SV_TABLE         } from '../../modules/local/sv_table'
include { IGV_REPORT       } from '../../modules/local/igv_report'
include { SV_CIRCOS            } from '../../modules/local/sv_circos'
include { SV_JUNCTION_READS     } from '../../modules/local/sv_junction_reads'
include { SV_JUNCTION_CONSENSUS } from '../../modules/local/sv_junction_consensus'

workflow SV_ANNOTATE_REPORT {

    take:
    ch_sv_calls      // [ meta, caller, vcf.gz, tbi ]
    ch_bam           // [ meta, sizes, is_transcripts, bam, bai ]
    ch_fasta         // path
    ch_fai           // path

    main:
    ch_versions = Channel.empty()
    def callers = params.structural_variant_caller.split(',').collect { it.trim() }
    // empty placeholder files (distinct names, otherwise Nextflow reports an input file name collision)
    def no_merged  = file("${projectDir}/assets/NO_MERGED",  checkIfExists: true)
    def no_annot   = file("${projectDir}/assets/NO_ANNOTSV", checkIfExists: true)
    def no_targets = file("${projectDir}/assets/NO_TARGETS", checkIfExists: true)

    /*
     * 1. unique IDs, plain VCF
     */
    SV_PREPARE_VCF( ch_sv_calls.map { meta, caller, vcf, tbi -> [ meta, caller, vcf ] } )
    ch_versions = ch_versions.mix(SV_PREPARE_VCF.out.versions.first())

    // one entry per sample with all caller VCFs, in the order given by --structural_variant_caller
    ch_grouped = SV_PREPARE_VCF.out.vcf
        .map { meta, caller, vcf -> [ meta.id, meta, caller, vcf ] }
        .groupTuple(by: 0, size: callers.size())
        .map { id, metas, names, vcfs ->
            def order = (0..<names.size()).toList().sort(false) { callers.indexOf(names[it]) }
            [ metas[0], order.collect { names[it] }, order.collect { vcfs[it] } ]
        }

    /*
     * 2. merge callers
     */
    if (callers.size() > 1) {
        // translocations: one orientation label for all callers (and orientation for dysgu / DeBreak from close oriented calls of
        // other callers), otherwise the same event of two callers lands in different Jasmine graphs; --sv_tra_orient false = off
        ch_for_merge = ch_grouped
        if (!params.containsKey('sv_tra_orient') || params.sv_tra_orient) {
            SV_TRA_ORIENT( ch_grouped )
            ch_versions  = ch_versions.mix(SV_TRA_ORIENT.out.versions.first())
            // keep the order of --structural_variant_caller (SUPP_VEC follows the file order)
            ch_for_merge = SV_TRA_ORIENT.out.vcf.map { meta, names, vcfs ->
                [ meta, names, names.collect { n -> vcfs.find { it.name.endsWith(".${n}.prepared.vcf") } } ]
            }
        }
        JASMINE_MERGE( ch_for_merge )
        ch_versions = ch_versions.mix(JASMINE_MERGE.out.versions.first())
        ch_merged   = JASMINE_MERGE.out.vcf.map { meta, names, vcf -> [ meta, vcf ] }
    } else {
        ch_merged   = ch_grouped.map { meta, names, vcfs -> [ meta, vcfs instanceof List ? vcfs[0] : vcfs ] }
    }

    /*
     * 3. AnnotSV
     */
    if (!params.skip_annotsv) {
        if (params.annotsv_dir) {
            ch_annot_dir = Channel.value(file(params.annotsv_dir, checkIfExists: true))
        } else {
            ANNOTSV_INSTALL()
            ch_annot_dir = ANNOTSV_INSTALL.out.annotations.first()
        }
        ANNOTSV( ch_merged, ch_annot_dir )
        ch_versions = ch_versions.mix(ANNOTSV.out.versions.first())
        ch_annot    = ANNOTSV.out.tsv
    } else {
        ch_annot    = Channel.empty()
    }

    /*
     * refGene (UCSC) for breakpoint gene annotation and the IGV gene track
     */
    ch_refgene_txt = Channel.value(file(params.refgene ?: params.refgene_url))
    REFGENE_PREP( ch_refgene_txt )
    ch_versions = ch_versions.mix(REFGENE_PREP.out.versions)

    /*
     * 4. table
     */
    ch_merged_for_table = params.structural_variant_caller.split(',').size() > 1 ? ch_merged : Channel.empty()
    ch_table_in = ch_grouped
        .join(ch_merged_for_table, remainder: true)
        .join(ch_annot, remainder: true)
        .filter { it[1] != null }
        .map { meta, names, vcfs, merged, annot -> [ meta, names, vcfs, merged ?: no_merged, annot ?: no_annot ] }

    ch_targets = Channel.value(params.mosdepth_bed ? file(params.mosdepth_bed, checkIfExists: true) : no_targets)
    SV_TABLE( ch_table_in, ch_refgene_txt, ch_targets )
    ch_versions = ch_versions.mix(SV_TABLE.out.versions.first())

    /*
     * 5. igv-reports
     */
    ch_igv_in = SV_TABLE.out.top
        .join( ch_bam.map { meta, sizes, is_tx, bam, bai -> [ meta, bam, bai ] } )
    // optional BED with the Cas9 cut sites (track in the IGV view, red triangles in the split-read view)
    ch_cuts = Channel.value(params.igv_cut_bed ? file(params.igv_cut_bed, checkIfExists: true) : file("${projectDir}/assets/NO_CUTS", checkIfExists: true))
    // optional protein-domain BED (UCSC unipDomain.bb converted with bigBedToBed) for the fusion protein figure
    ch_domains = Channel.value(params.protein_domains_bed ? file(params.protein_domains_bed, checkIfExists: true) : file("${projectDir}/assets/NO_DOMAINS", checkIfExists: true))
    IGV_REPORT( ch_igv_in, REFGENE_PREP.out.bed, REFGENE_PREP.out.tbi, ch_fasta, ch_fai, ch_cuts, ch_domains )
    ch_versions = ch_versions.mix(IGV_REPORT.out.versions.first())

    /*
     * 6. junction consensus (spoa) for primer design - on by default (params.run_sv_consensus = false switches it off; image: params.container_spoa)
     */
    ch_consensus = Channel.empty()
    if (params.run_sv_consensus != false) {
        ch_junc_in = SV_TABLE.out.top
            .map { meta, bedpe, rows, yaml, track -> [ meta, rows ] }
            .join( IGV_REPORT.out.support_bam )
        SV_JUNCTION_READS( ch_junc_in )
        SV_JUNCTION_CONSENSUS( SV_JUNCTION_READS.out.dir )
        ch_versions  = ch_versions.mix(SV_JUNCTION_CONSENSUS.out.versions.first())
        ch_consensus = SV_JUNCTION_CONSENSUS.out.fasta
    }

    /*
     * 7. Circos overview of all events (params.run_sv_circos = false switches it off)
     */
    ch_circos = Channel.empty()
    if (params.run_sv_circos != false) {
        // UCSC cytoBand (Giemsa bands, centromeres): params.cytoband (local file) or params.cytoband_url; params.cytoband = false -> plain chromosomes
        ch_cyto = Channel.value(params.cytoband == false ? file("${projectDir}/assets/NO_CYTOBAND", checkIfExists: true) : file(params.cytoband ?: params.cytoband_url))
        SV_CIRCOS( SV_TABLE.out.tsv, ch_fai.first(), ch_cyto )
        ch_versions = ch_versions.mix(SV_CIRCOS.out.versions.first())
        ch_circos   = SV_CIRCOS.out.circos
    }

    emit:
    xlsx        = SV_TABLE.out.xlsx
    tsv         = SV_TABLE.out.tsv
    html        = IGV_REPORT.out.html
    consensus   = ch_consensus
    circos      = ch_circos
    ch_versions
}
