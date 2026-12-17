//
// A subworkflow to call SNVs by sentieon dnascope with a machine learning model.
//

include { ADD_VARCALLER_TO_BED                     } from '../../../modules/local/add_varcallername_to_bed'
include { BCFTOOLS_ANNOTATE                        } from '../../../modules/nf-core/bcftools/annotate/main'
include { BCFTOOLS_PLUGINSETGT as ML_RESCUE_HET    } from '../../../modules/nf-core/bcftools/pluginsetgt/main'
include { BCFTOOLS_PLUGINSETGT as ML_RESCUE_HOMALT } from '../../../modules/nf-core/bcftools/pluginsetgt/main'
include { BCFTOOLS_NORM as REMOVE_DUPLICATES_SEN   } from '../../../modules/nf-core/bcftools/norm/main'
include { BCFTOOLS_NORM as SPLIT_MULTIALLELICS_SEN } from '../../../modules/nf-core/bcftools/norm/main'
include { SENTIEON_DNAMODELAPPLY                   } from '../../../modules/nf-core/sentieon/dnamodelapply/main'
include { SENTIEON_DNASCOPE                        } from '../../../modules/nf-core/sentieon/dnascope/main'
include { SENTIEON_GVCFTYPER                       } from '../../../modules/nf-core/sentieon/gvcftyper/main'

workflow CALL_SNV_SENTIEON {
    take:
        ch_bam_bai         // channel: [mandatory] [ val(meta), path(bam), path(bai) ]
        ch_snv_call_region // channel: [optional] [ val(meta), path(bed) ]
        ch_case_info       // channel: [mandatory] [ val(case_info) ]
        ch_dbsnp           // channel: [mandatory] [ val(meta), path(vcf) ]
        ch_dbsnp_index     // channel: [mandatory] [ val(meta), path(tbi) ]
        ch_foundin_header  // channel: [mandatory] [ path(header) ]
        ch_genome_chrsizes // channel: [mandatory] [ path(chrsizes) ]
        ch_genome_fai      // channel: [mandatory] [ val(meta), path(fai) ]
        ch_genome_fasta    // channel: [mandatory] [ val(meta), path(fasta) ]
        ch_ml_model        // channel: [mandatory] [ val(meta), path(model) ]
        ch_pcr_indel_model // channel: [optional] [ val(sentieon_dnascope_pcr_indel_model) ]
        val_skip_ml_rescue // boolean: skip ML-based rescue of 0/0 calls before GVCFtyper

    main:
        // Combine bam and intervals
        bam_bai_intervals = ch_bam_bai.combine(ch_snv_call_region)
            .map{
                meta, bam, bai, _meta2, interval -> [meta, bam, bai, interval]
            }

        SENTIEON_DNASCOPE(
            bam_bai_intervals,
            ch_genome_fasta,
            ch_genome_fai,
            ch_dbsnp,
            ch_dbsnp_index,
            ch_ml_model,
            ch_pcr_indel_model,
            '',   // no per-sample VCF; variants are joint genotyped from the gVCFs below
            true
        )

        ch_dnamodelapply_in = SENTIEON_DNASCOPE.out.gvcf
            .join(SENTIEON_DNASCOPE.out.gvcf_tbi, failOnMismatch:true, failOnDuplicate:true)

        SENTIEON_DNAMODELAPPLY ( ch_dnamodelapply_in, ch_genome_fasta, ch_genome_fai, ch_ml_model )

        // DNAModelApply keeps the input format: its "vcf" output is a gVCF here
        ch_ml_rescue_in = SENTIEON_DNAMODELAPPLY.out.vcf
            .join(SENTIEON_DNAMODELAPPLY.out.tbi, failOnMismatch:true, failOnDuplicate:true)

        if (val_skip_ml_rescue) {
            ch_gvcf_for_typer = ch_ml_rescue_in
        } else {
            // Rescue 0/0 calls where P(0/0) = FORMAT/ML[0] <= params.ml_prob_threshold, by setting GT
            // to the most likely non-ref genotype. Biallelic records only (ALT = X,<NON_REF>), where
            // ML[1] = P(0/1) and ML[2] = P(1/1). See ext.args2 in the config.
            ML_RESCUE_HET ( ch_ml_rescue_in, 'q', "c:'0/1'", [], [] )
            ch_rescue_het = ML_RESCUE_HET.out.vcf
                .join(ML_RESCUE_HET.out.tbi, failOnMismatch:true, failOnDuplicate:true)

            ML_RESCUE_HOMALT ( ch_rescue_het, 'q', "c:'1/1'", [], [] )
            ch_gvcf_for_typer = ML_RESCUE_HOMALT.out.vcf
                .join(ML_RESCUE_HOMALT.out.tbi, failOnMismatch:true, failOnDuplicate:true)
        }

        ch_gvcf_tbi = ch_gvcf_for_typer
            .map { _meta, gvcf, tbi -> return [gvcf, tbi] }

        ch_gvcftyper_in = ch_case_info
            .combine(ch_gvcf_tbi)
            .groupTuple(sort: { a, b -> a.name <=> b.name })
            .combine(ch_snv_call_region)
            .map { meta, gvcfs, tbis, _meta2, interval -> return [meta, gvcfs, tbis, interval] }

        SENTIEON_GVCFTYPER(
            ch_gvcftyper_in,
            ch_genome_fasta,
            ch_genome_fai,
            ch_dbsnp,
            ch_dbsnp_index
        )

        ch_split_multi_in = SENTIEON_GVCFTYPER.out.vcf_gz
            .join(SENTIEON_GVCFTYPER.out.vcf_gz_tbi, failOnMismatch:true, failOnDuplicate:true)

        SPLIT_MULTIALLELICS_SEN(ch_split_multi_in, ch_genome_fasta)
        ch_remove_dup_in = SPLIT_MULTIALLELICS_SEN.out.vcf
                            .map{meta, vcf ->
                                    return [meta, vcf, []]}

        REMOVE_DUPLICATES_SEN(ch_remove_dup_in, ch_genome_fasta)

        ch_varcallerinfo = ch_genome_chrsizes.flatten().map{chromsizes ->
            return [[id:'sentieon_dnascope'], chromsizes]
            }

        ADD_VARCALLER_TO_BED (ch_varcallerinfo)
        ch_varcallerbed = ADD_VARCALLER_TO_BED.out.gz_tbi
            .map{_meta, bed, tbi -> return [bed, tbi]}

        ch_annotate_in = REMOVE_DUPLICATES_SEN.out.vcf
            .join(REMOVE_DUPLICATES_SEN.out.tbi)
            .combine(ch_varcallerbed)
            .combine(ch_foundin_header)
            .map { meta, vcf, vcf_tbi, bed, bed_tbi, hdr -> return [meta, vcf, vcf_tbi, bed, bed_tbi, [], hdr, []] }

        BCFTOOLS_ANNOTATE(ch_annotate_in)

    emit:
        gvcf     = SENTIEON_DNAMODELAPPLY.out.vcf // channel: [ val(meta), path(gvcf) ]
        gvcf_tbi = SENTIEON_DNAMODELAPPLY.out.tbi // channel: [ val(meta), path(gvcf_tbi) ]
        tabix    = BCFTOOLS_ANNOTATE.out.tbi      // channel: [ val(meta), path(tbi) ]
        vcf      = BCFTOOLS_ANNOTATE.out.vcf      // channel: [ val(meta), path(vcf) ]
}
