/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PARSE_SAMPLESHEET           } from '../subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline'
include { maId; idHash; idTool        } from '../subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline'
include { SNP2GENE                    } from '../subworkflows/local/snp2gene/main'
include { MAGMA_PASCALX_BASELINE_GWAS_CONVERTER } from '../modules/local/magma_pascalx_baseline_gwas_converter/main'
include { RUN_MAGMA                   } from '../subworkflows/local/run_magma/main'
include { MEAN_SNP_PVALUE             } from '../modules/local/mean_snp_pvalue/main'
include { GENE_META                   } from '../modules/local/gene_meta/main'
include { PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER } from '../modules/local/pascalx_mbat_combo_report_mapping_converter/main'
include { REPORT_GENE_INFO            } from '../modules/local/report_gene_info/main'
include { RUN_PASCALX                 } from '../subworkflows/local/run_pascalx/main'
include { RUN_MBAT_COMBO              } from '../subworkflows/local/run_mbat_combo/main'
include { RUN_VEGAS2                  } from '../subworkflows/local/run_vegas2/main'
include { BUILD_REPORT_DATA           } from '../modules/local/build_report_data/main'
include { MULTIQC                     } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap            } from 'plugin/nf-schema'
include { paramsSummaryMultiqc        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText      } from '../subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GWASGENEASSOCIATIONTESTING {

    take:
    ch_samplesheet           // channel: raw CSV row maps from splitCsv
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    _outdir

    main:

    ch_versions = channel.empty()

    // =========================================================================
    // REFERENCE FILES, checked before any task starts. Checks across
    // parameters: validateInputParameters() (utils_nfcore_..._pipeline)
    // =========================================================================

    def bim_file = file(params.bim_file, checkIfExists: true)
    def gtf_file = file(params.gtf_file, checkIfExists: true)
    // GTEx v8 is hg38, the lookup table maps it to hg19
    def gtex_lookup = params.gtex_lookup_table ? file(params.gtex_lookup_table, checkIfExists: true) : []

    // fastBAT and mBAT are parts of mBAT-combo, all three come from MBAT_COMBO
    def run_mbat_task = params.run_mbat_combo || params.run_fastbat || params.run_mbat
    // One PLINK panel for MAGMA, PascalX, mBAT-combo and VEGAS2, checked once
    def needs_bfile = params.run_magma || run_mbat_task || params.run_vegas2 ||
                      (params.run_pascalx && !params.pascalx_refpanel_dir)
    def bfile_trio  = needs_bfile ? bfileTrio(params.bfile_dir) : []

    // =========================================================================
    // 1. SAMPLESHEET -> ANALYSES (PARSE_SAMPLESHEET in
    //    subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline)
    //    Ids are hashes of all settings of a step (sigId), so equal ids = shared
    //    step; rows with several GWAS files are scored per GWAS and combined by
    //    GENE_META
    // =========================================================================

    PARSE_SAMPLESHEET(ch_samplesheet)

    ch_gwas_files                = PARSE_SAMPLESHEET.out.gwas_files
    ch_positional_mapping_params = PARSE_SAMPLESHEET.out.positional_params
    ch_eqtl_mapping_params       = PARSE_SAMPLESHEET.out.eqtl_params
    ch_hic_mapping_params        = PARSE_SAMPLESHEET.out.hic_params
    ch_tom_params                = PARSE_SAMPLESHEET.out.tom_params
    ch_tom_map_params            = PARSE_SAMPLESHEET.out.tom_map_params
    ch_merge_params              = PARSE_SAMPLESHEET.out.merge_params
    ch_magma_params              = PARSE_SAMPLESHEET.out.scoring_params
    ch_meta_requests             = PARSE_SAMPLESHEET.out.meta_requests
    ch_magma_manifest            = PARSE_SAMPLESHEET.out.magma_manifest
    ch_report_order              = PARSE_SAMPLESHEET.out.report_order

    // =========================================================================
    // 2. SNP-TO-GENE MAPPING: positional, eQTL, Hi-C, TOM, merged per row
    //    (subworkflows/local/snp2gene)
    // =========================================================================

    SNP2GENE(
        ch_positional_mapping_params,
        ch_eqtl_mapping_params,
        ch_hic_mapping_params,
        ch_tom_params,
        ch_tom_map_params,
        ch_merge_params,
        bim_file,
        gtf_file,
        gtex_lookup
    )
    ch_versions = ch_versions.mix(SNP2GENE.out.versions)

    // =========================================================================
    // 3. SHARED SCORING INPUTS: built once, used by several methods
    // =========================================================================

    // [ meta, annot ]: the merged mapping of every row (MAGMA, PascalX, mBAT-combo, baselines)
    ch_mapping_input = ch_magma_params
        .map { m -> [ m.mapping_id, m ] }
        .combine( SNP2GENE.out.annot.map { m, f -> [ m.mapping_id, f ] }, by: 0 )
        .map { _id, m, annot -> [ m, annot ] }

    // GWAS input (SNP P) of MAGMA, PascalX, the baselines and the report's SNP p-values,
    // converted once per GWAS and shared by all of them
    ch_tool_gwas = channel.empty()
    if (params.run_magma || params.run_pascalx || params.baseline_methods || !params.skip_streamlit_report) {
        MAGMA_PASCALX_BASELINE_GWAS_CONVERTER(
            ch_gwas_files,
            bim_file
        )
        ch_versions  = ch_versions.mix(MAGMA_PASCALX_BASELINE_GWAS_CONVERTER.out.versions.first())
        ch_tool_gwas = MAGMA_PASCALX_BASELINE_GWAS_CONVERTER.out.pval   // [ meta (phenocode = gwas_key), <gwas_key>.pval ]
    }

    // Gene annotation (gene_id chr start end strand symbol) for PascalX, mBAT-combo and the report
    if (params.run_pascalx || run_mbat_task || !params.skip_streamlit_report) {
        PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER(gtf_file)
        ch_versions        = ch_versions.mix(PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER.out.versions)
        // Value channel, so it reaches every scoring task
        ch_gene_annotation = PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER.out.annotation.first()
    }

    // =========================================================================
    // 4. GENE SCORING: MAGMA, PascalX, mBAT-combo (fastBAT, mBAT), VEGAS2,
    //    baselines (the order of the schema and the report)
    // =========================================================================

    ch_gene_scores = channel.empty()

    // MAGMA: scores the merged .annot of every row (subworkflows/local/run_magma)
    if (params.run_magma) {
        RUN_MAGMA(ch_mapping_input, ch_tool_gwas, bfile_trio)
        ch_versions    = ch_versions.mix(RUN_MAGMA.out.versions)
        ch_gene_scores = ch_gene_scores.mix(RUN_MAGMA.out.genes_out)
    }

    // PascalX: build + reference panel + scoring, mode-specific rows (subworkflows/local/run_pascalx)
    if (params.run_pascalx) {
        RUN_PASCALX(ch_mapping_input, ch_tool_gwas, bfile_trio, bim_file, ch_gene_annotation)
        ch_versions    = ch_versions.mix(RUN_PASCALX.out.versions)
        ch_gene_scores = ch_gene_scores.mix(RUN_PASCALX.out.genes_out)
    }

    // mBAT-combo, fastBAT, mBAT: .ma conversion + one MBAT_COMBO task per GWAS x mapping +
    // one .genes.out per reported tool (subworkflows/local/run_mbat_combo)
    if (run_mbat_task) {
        // ma_id: the .ma of the row's GWAS x sample size, shared by all mappings of it
        RUN_MBAT_COMBO(
            ch_mapping_input.map { m, annot -> [ m + [ ma_id: maId(m) ], annot ] },
            ch_gwas_files,
            bfile_trio,
            ch_gene_annotation
        )
        ch_versions    = ch_versions.mix(RUN_MBAT_COMBO.out.versions)
        ch_gene_scores = ch_gene_scores.mix(RUN_MBAT_COMBO.out.genes_out)
    }

    // VEGAS2: input building + vegas2v2 + .genes.out conversion (subworkflows/local/run_vegas2).
    // Window-only rows; its .genes.out go into the meta-analysis and the report like the others
    if (params.run_vegas2) {
        RUN_VEGAS2(ch_magma_params, ch_gwas_files, bim_file, bfile_trio, gtf_file)
        ch_versions    = ch_versions.mix(RUN_VEGAS2.out.versions)
        ch_gene_scores = ch_gene_scores.mix(RUN_VEGAS2.out.genes_out)
    }

    // Baselines: one task and one tool ("baseline-<method>") per method
    if (params.baseline_methods) {
        def baseline_methods = parseBaselineMethods(params.baseline_methods)
        log.info "Baseline gene-scoring methods: ${baseline_methods.join(', ')}"

        // [ meta, pval, annot ]: every row with the converted GWAS of its gwas_key
        ch_baseline_input = ch_mapping_input
            .map { meta, annot -> [ meta.gwas_key, meta, annot ] }
            .combine( ch_tool_gwas.map { meta, pval -> [ meta.phenocode, pval ] }, by: 0 )
            .map { _key, meta, annot, pval -> [ meta, pval, annot ] }
            .combine( channel.fromList(baseline_methods) )
            .map { meta, pval, annot, method ->
                [ meta + [ id: meta.id.replace('magma_', "baseline-${method}_"), method: method ], pval, annot ]
            }
        MEAN_SNP_PVALUE(ch_baseline_input)
        ch_versions    = ch_versions.mix(MEAN_SNP_PVALUE.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MEAN_SNP_PVALUE.out.genes_out)
    }

    // =========================================================================
    // 5. META-ANALYSIS: per method over the per-GWAS results of a multi-GWAS
    //    row, in row order (GENE_META)
    // =========================================================================

    // Parts that exist only for the meta-analysis stay out of the reports
    ch_meta_input = ch_meta_requests
        .flatMap { req -> req.parts.withIndex().collect { h, i -> [ h, req, i ] } }
        .combine( ch_gene_scores.map { m, f -> [ idHash(m.id), idTool(m.id), f ] }, by: 0 )
        .map { _h, req, i, tool, f -> [ groupKey("${tool}_${req.hash}".toString(), req.parts.size()), req, tool, i, f ] }
        .groupTuple()
        .map { _key, reqs, tools, idxs, files ->
            // Exactly one result per part, else the meta-analysis would mix studies
            if (idxs.sort(false) != (0..<reqs[0].parts.size()).toList()) {
                error "FATAL: meta-analysis ${tools[0]}_${reqs[0].hash} got parts ${idxs.sort(false)}, " +
                      "expected each of 0..${reqs[0].parts.size() - 1} once."
            }
            def ordered = [ idxs, files ].transpose().sort { a -> a[0] }.collect { a -> a[1] }
            [ reqs[0].meta + [ id: "${tools[0]}_${reqs[0].hash}".toString() ], ordered ]
        }
    GENE_META(ch_meta_input)
    ch_versions    = ch_versions.mix(GENE_META.out.versions.first())
    ch_gene_scores = ch_gene_scores
        .filter { m, _f -> !m.meta_part }
        .mix(GENE_META.out.genes_out)

    // =========================================================================
    // 6. REPORT DATA: data bundle for the Streamlit report (report_app/)
    // =========================================================================

    if (!params.skip_streamlit_report) {
        // Gene types and merged exons, only the report needs them
        REPORT_GENE_INFO(gtf_file)
        ch_versions = ch_versions.mix(REPORT_GENE_INFO.out.versions)

        def report_tissue_map = params.report_tissue_map
            ? file(params.report_tissue_map, checkIfExists: true)
            : file("${projectDir}/assets/report_tissue_map.yml", checkIfExists: true)
        def ch_source_pkls = channel.value([])
        def ch_hic_regions = channel.value([])
        if (params.report_snp_lists) {
            ch_source_pkls = SNP2GENE.out.source_pkls.map { _meta, f -> f }.collect(sort: true).ifEmpty([])
            ch_hic_regions = SNP2GENE.out.hic_regions.map { _meta, f -> f }.collect(sort: true).ifEmpty([])
        }
        BUILD_REPORT_DATA(
            ch_gene_scores.map { _meta, f -> f }.collect(sort: true),
            SNP2GENE.out.annot.map { _meta, f -> f }.collect(sort: true),
            ch_magma_manifest,
            SNP2GENE.out.merge_manifest,
            ch_gene_annotation,
            REPORT_GENE_INFO.out.gene_types,
            REPORT_GENE_INFO.out.gene_exons,
            ch_tool_gwas.map { _meta, f -> f }.collect(sort: true),
            ch_source_pkls,
            ch_hic_regions,
            report_tissue_map,
            ch_report_order,
            bim_file
        )
        ch_versions = ch_versions.mix(BUILD_REPORT_DATA.out.versions)
    }

    // =========================================================================
    // 7. MULTIQC: nf-core default report (versions, parameters, methods);
    //    results are compared in the Streamlit report (report_app/)
    // =========================================================================

    def ch_collated_versions = softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:     'nf_core_gwasgeneassociationtesting_software_mqc_versions.yml',
            sort:     true,
            newLine:  true
        )

    def ch_summary_params   = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))

    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

    def ch_mqc_config = multiqc_config
        ? file(multiqc_config, checkIfExists: true)
        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)
    def ch_mqc_logo = multiqc_logo ? file(multiqc_logo, checkIfExists: true) : []

    ch_multiqc_files = channel.empty()
        .mix(ch_collated_versions)
        .mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        .mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
        .collect()
        .map { files -> [ [ id: 'multiqc_report' ], files, ch_mqc_config, ch_mqc_logo, [], [] ] }

    MULTIQC(ch_multiqc_files)

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    gene_scores    = ch_gene_scores
    mappings       = SNP2GENE.out.annot
    versions       = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The one complete .bed/.bim/.fam trio in dir; several panels or a lone file stop the run,
// since each tool would otherwise pick "the first" file on its own
def bfileTrio(dir) {
    if (!dir) {
        error "FATAL: --bfile_dir (PLINK reference panel) is required for MAGMA, mBAT-combo, VEGAS2 and " +
              "PascalX without --pascalx_refpanel_dir."
    }
    def panel_files = ["bed", "bim", "fam"].collectMany { ext -> files("${dir}/*.${ext}") }
    def by_prefix = panel_files.groupBy { f -> f.baseName }
    def complete  = by_prefix.findAll { _p, fs -> fs.collect { f -> f.extension }.toSet() == ['bed', 'bim', 'fam'].toSet() }
    if (by_prefix.size() != 1 || complete.size() != 1) {
        error "FATAL: --bfile_dir ${dir} must hold exactly one PLINK panel (<prefix>.bed/.bim/.fam); " +
              "found: ${panel_files.collect { f -> f.name }.sort() ?: 'none'}. Move the other files elsewhere."
    }
    return complete.values().first().sort { f -> f.name }
}

// params.baseline_methods (comma string) -> list. The values (METHODS in bin/mean_snp_pvalue.py)
// are checked by the pattern in nextflow_schema.json
def parseBaselineMethods(value) {
    return value.toString().split(',').collect { v -> v.trim() }.findAll { v -> v }.unique()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
