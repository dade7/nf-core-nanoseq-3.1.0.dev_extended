/*
 * Structural variant calling
 */

include { SNIFFLES                              } from '../../modules/local/sniffles'
include { SNIFFLES2                             } from '../../modules/nf-core/sniffles'
include { BCFTOOLS_SORT as SNIFFLES2_SORT_VCF   } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_TABIX as SNIFFLES2_TABIX_VCF    } from '../../modules/nf-core/tabix/tabix/main'
include { BCFTOOLS_SORT as SNIFFLES_SORT_VCF    } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_BGZIP as SNIFFLES_BGZIP_VCF     } from '../../modules/nf-core/tabix/bgzip/main'
include { TABIX_TABIX as SNIFFLES_TABIX_VCF     } from '../../modules/nf-core/tabix/tabix/main'
include { CUTESV                                } from '../../modules/local/cutesv'
include { BCFTOOLS_SORT as CUTESV_SORT_VCF      } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_BGZIP as CUTESV_BGZIP_VCF       } from '../../modules/nf-core/tabix/bgzip/main'
include { TABIX_TABIX as CUTESV_TABIX_VCF       } from '../../modules/nf-core/tabix/tabix/main'
include { DYSGU                                } from '../../modules/local/dysgu'
include { BCFTOOLS_SORT as DYSGU_SORT_VCF      } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_BGZIP as DYSGU_BGZIP_VCF       } from '../../modules/nf-core/tabix/bgzip/main'
include { TABIX_TABIX as DYSGU_TABIX_VCF       } from '../../modules/nf-core/tabix/tabix/main'
include { SEVERUS                               } from '../../modules/local/severus'
include { BCFTOOLS_SORT as SEVERUS_SORT_VCF     } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_TABIX as SEVERUS_TABIX_VCF      } from '../../modules/nf-core/tabix/tabix/main'
include { DEBREAK                                } from '../../modules/local/debreak'
include { BCFTOOLS_SORT as DEBREAK_SORT_VCF      } from '../../modules/nf-core/bcftools/sort/main'
include { TABIX_BGZIP as DEBREAK_BGZIP_VCF       } from '../../modules/nf-core/tabix/bgzip/main'
include { TABIX_TABIX as DEBREAK_TABIX_VCF       } from '../../modules/nf-core/tabix/tabix/main'


workflow STRUCTURAL_VARIANT_CALLING {

    take:
    ch_view_sortbam
    ch_fasta
    ch_fai

    main:
    // every enabled caller adds [ meta, caller_name, sorted vcf.gz, tbi ] to this channel
    ch_sv_calls = Channel.empty()
    ch_versions = Channel.empty()

    def callers = params.structural_variant_caller.split(',').collect { it.trim() }

    if (callers.contains('sniffles')) {
        SNIFFLES( ch_view_sortbam )
        SNIFFLES_SORT_VCF( SNIFFLES.out.sv_calls )
        SNIFFLES_TABIX_VCF( SNIFFLES_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( SNIFFLES_SORT_VCF.out.vcf.join(SNIFFLES_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'sniffles', vcf, tbi ] } )
        ch_versions = ch_versions.mix(SNIFFLES.out.versions, SNIFFLES_SORT_VCF.out.versions, SNIFFLES_TABIX_VCF.out.versions)
    }

    if (callers.contains('sniffles2')) {
        SNIFFLES2( ch_view_sortbam, ch_fasta )
        SNIFFLES2_SORT_VCF( SNIFFLES2.out.sv_calls )
        SNIFFLES2_TABIX_VCF( SNIFFLES2_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( SNIFFLES2_SORT_VCF.out.vcf.join(SNIFFLES2_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'sniffles2', vcf, tbi ] } )
        ch_versions = ch_versions.mix(SNIFFLES2.out.versions, SNIFFLES2_SORT_VCF.out.versions, SNIFFLES2_TABIX_VCF.out.versions)
    }

    if (callers.contains('cutesv')) {
        CUTESV( ch_view_sortbam, ch_fasta )
        CUTESV_SORT_VCF( CUTESV.out.sv_calls )
        CUTESV_TABIX_VCF( CUTESV_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( CUTESV_SORT_VCF.out.vcf.join(CUTESV_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'cutesv', vcf, tbi ] } )
        ch_versions = ch_versions.mix(CUTESV.out.versions, CUTESV_SORT_VCF.out.versions, CUTESV_TABIX_VCF.out.versions)
    }

    if (callers.contains('dysgu')) {
        DYSGU( ch_view_sortbam, ch_fasta )
        DYSGU_SORT_VCF( DYSGU.out.sv_calls )
        DYSGU_TABIX_VCF( DYSGU_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( DYSGU_SORT_VCF.out.vcf.join(DYSGU_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'dysgu', vcf, tbi ] } )
        ch_versions = ch_versions.mix(DYSGU.out.versions, DYSGU_SORT_VCF.out.versions, DYSGU_TABIX_VCF.out.versions)
    }

    if (callers.contains('debreak')) {
        DEBREAK( ch_view_sortbam, ch_fasta )
        DEBREAK_SORT_VCF( DEBREAK.out.sv_calls )
        DEBREAK_TABIX_VCF( DEBREAK_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( DEBREAK_SORT_VCF.out.vcf.join(DEBREAK_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'debreak', vcf, tbi ] } )
        ch_versions = ch_versions.mix(DEBREAK.out.versions, DEBREAK_SORT_VCF.out.versions, DEBREAK_TABIX_VCF.out.versions)
    }

    if (callers.contains('severus')) {
        SEVERUS( ch_view_sortbam, ch_fasta )
        SEVERUS_SORT_VCF( SEVERUS.out.sv_calls )
        SEVERUS_TABIX_VCF( SEVERUS_SORT_VCF.out.vcf )
        ch_sv_calls = ch_sv_calls.mix( SEVERUS_SORT_VCF.out.vcf.join(SEVERUS_TABIX_VCF.out.tbi).map { meta, vcf, tbi -> [ meta, 'severus', vcf, tbi ] } )
        ch_versions = ch_versions.mix(SEVERUS.out.versions, SEVERUS_SORT_VCF.out.versions, SEVERUS_TABIX_VCF.out.versions)
    }

    emit:
    ch_sv_calls                 // [ meta, caller, vcf.gz, tbi ]  - one entry per caller and sample
    ch_versions
}
