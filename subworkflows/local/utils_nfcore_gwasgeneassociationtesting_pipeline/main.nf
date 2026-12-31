//
// Subworkflow with functionality specific to the nf-core/gwasgeneassociationtesting pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/gwasgeneassociationtesting ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/gwasgeneassociationtesting/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null        // cli_typecast: null keeps the nf-schema default
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Validate pipeline-specific parameters
    //
    validateInputParameters()

    //
    // Load GWAS samplesheet rows as a channel of maps.
    // Full parsing (MD5 IDs, channel splitting) is done by PARSE_SAMPLESHEET (below),
    // called from GWASGENEASSOCIATIONTESTING.
    //
    ch_samplesheet = channel
        .fromPath(input)
        // quote: a cell may hold a comma-separated GWAS list in quotes, e.g. "[a.gz,b.gz]"
        .splitCsv(header: true, quote: '"')

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO PARSE THE SAMPLESHEET
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Samplesheet -> analyses: one parsed row per samplesheet row, checked across rows, then
// split into the inputs of the pipeline's steps.
//   - Ids are hashes of all settings of a step (sigId()), so equal ids = shared step
//     (docs/usage.md#analysis-ids).
//   - Rows with several GWAS files are scored per GWAS ("parts", linkMetaParts()) and
//     combined by GENE_META (meta_requests).
//   - Per-row checks happen while parsing, cross-row checks in checkSamplesheet(); every
//     output reads ch_raw_input, so an inconsistent samplesheet stops before any task starts.
// The id helpers (maId(), idHash(), idTool()) are also included by the main workflow.
//

workflow PARSE_SAMPLESHEET {

    take:
    ch_samplesheet   // channel: raw CSV row maps from splitCsv

    main:

    ch_parsed_rows = ch_samplesheet.map { row ->
        def pheno      = row.gwas_phenocode?.toString()?.trim()
        def gwas_paths = parseList(row.gwas_file)
        def ns         = parseList(row.num_samples)

        if (!pheno || !gwas_paths || !ns) {
            error "FATAL: Row missing mandatory GWAS data (phenocode, file, or samples).\nOffending row: ${row}"
        }
        if (gwas_paths.size() != ns.size()) {
            error "FATAL: Row '${pheno}' lists ${gwas_paths.size()} GWAS file(s) but ${ns.size()} sample " +
                  "size(s); give one num_samples per GWAS file, in the same order."
        }
        ns.each { n ->
            if (!(n ==~ /\d+/) || (n as long) < 1) {
                error "FATAL: Row '${pheno}': num_samples must be positive integers, got '${n}'."
            }
        }

        def gwas_files  = gwas_paths.collect { path -> file(path, checkIfExists: true) }
        def gwas_keys   = gwas_files.collect { f -> gwasKey(f) }
        def is_meta     = gwas_files.size() > 1
        // The same study twice would count its evidence twice in GENE_META
        def repeated = gwas_files.collect { f -> canonicalPath(f) }.countBy { f -> f }.findAll { _f, k -> k > 1 }
        if (repeated) {
            error "FATAL: Row '${pheno}' lists the GWAS file(s) ${repeated.keySet().collect { f -> f.tokenize('/')[-1] }} " +
                  "more than once; a meta-analysis needs each study once."
        }
        // [ id, signature ] of every id of the row, checked across rows by checkSamplesheet()
        def sigs = gwas_files.withIndex().collect { f, i -> [ gwas_keys[i], canonicalPath(f) ] }
        def num_samples = is_meta ? ns.collect { n -> n as long }.sum().toString() : ns[0]
        // GWAS name for the report
        def gwas_name = row.gwas_label?.toString()?.trim() ?:
            gwas_files.collect { f -> gwasBaseName(f) }.join('+')

        // --- Positional ---
        def pos_window_up   = row.pos_window_up?.toString()?.trim() ?: ''
        def pos_window_down = row.pos_window_down?.toString()?.trim() ?: ''
        if ((pos_window_up as boolean) != (pos_window_down as boolean)) {
            error "FATAL: Row '${pheno}' sets only one of 'pos_window_up' / 'pos_window_down'; " +
                  "positional mapping needs both (0 for no extension)."
        }
        def has_pos = pos_window_up && pos_window_down
        def pos_id  = "SKIP_POS"
        if (has_pos) {
            def pos_sig = sigOf(up: pos_window_up, down: pos_window_down)
            pos_id = sigId('pos', pos_sig)
            sigs << [ pos_id, pos_sig ]
        }

        // --- eQTL ---
        def has_eqtl_file = row.eqtl_tissue_file && row.eqtl_tissue_file.trim() != ""
        def eqtl_id       = "SKIP_EQTL"
        def eqtl_file     = []
        def eqtl_base     = "SKIP_EQTL"
        def pval = ""; def tss = ""
        if (has_eqtl_file) {
            eqtl_file = file(row.eqtl_tissue_file, checkIfExists: true)
            eqtl_base = eqtl_file.simpleName
            pval = row.eqtl_pval_thresh?.toString()?.trim() ?: ""
            tss  = row.eqtl_tss_thresh?.toString()?.trim()  ?: ""
            def eqtl_sig = sigOf(file: canonicalPath(eqtl_file), pval: pval, tss: tss)
            eqtl_id = sigId('eqtl', eqtl_sig)
            sigs << [ eqtl_id, eqtl_sig ]
        } else {
            warnOrphans(row, pheno, ['eqtl_pval_thresh', 'eqtl_tss_thresh'], "'eqtl_tissue_file'")
        }

        // --- Hi-C ---
        def has_hic_file = row.hic_path && row.hic_path.trim() != ""
        def hic_id   = "SKIP_HIC"
        def hic_file = []
        def hic_base = "SKIP_HIC"
        def h_dist = ""; def h_score = ""; def h_up = ""; def h_down = ""; def h_res = ""; def h_anchor = ""
        if (has_hic_file) {
            hic_file = file(row.hic_path, checkIfExists: true)
            hic_base = hic_file.baseName
            h_dist  = row.hic_max_interaction_distance?.toString()?.trim() ?: ""
            h_score = row.min_hic_score?.toString()?.trim()                ?: ""
            h_up    = row.hic_promoter_upstream?.toString()?.trim()        ?: ""
            h_down  = row.hic_promoter_downstream?.toString()?.trim()      ?: ""
            h_res   = row.hic_resolution?.toString()?.trim()               ?: ""
            h_anchor = row.hic_anchor?.toString()?.trim()?.toLowerCase()    ?:
                       params.hic_anchor?.toString()?.trim()?.toLowerCase() ?: ""
            def hic_sig = sigOf(file: canonicalPath(hic_file), dist: h_dist, score: h_score, up: h_up,
                                down: h_down, res: h_res, anchor: h_anchor ?: 'promoter')
            hic_id = sigId('hic', hic_sig)
            sigs << [ hic_id, hic_sig ]
            // Only non-default anchors go into the meta (manifest column, labels)
            if (h_anchor == "promoter") h_anchor = ""
        } else {
            warnOrphans(row, pheno, ['hic_max_interaction_distance', 'min_hic_score', 'hic_promoter_upstream',
                    'hic_promoter_downstream', 'hic_resolution', 'hic_anchor'], "'hic_path'")
        }

        // --- TOM (nMAGMA co-expression network, needs eQTL on the same row) ---
        def tom_expr_path  = row.tom_expression_file?.toString()?.trim() ?: ''
        def tom_pairs_path = row.tom_pairs_file?.toString()?.trim() ?: ''
        if (tom_expr_path && tom_pairs_path) {
            error "FATAL: Row '${pheno}' sets both 'tom_expression_file' and 'tom_pairs_file'; " +
                  "give one of them."
        }
        def has_tom_file = (tom_expr_path || tom_pairs_path) as boolean
        def tom_given    = tom_pairs_path as boolean
        def tom_id     = "SKIP_TOM"
        def tommap_id  = "SKIP_TOM"
        def tom_file   = []
        def tom_base   = "SKIP_TOM"
        def tom_thresh = ""; def tom_beta = ""
        if (has_tom_file) {
            if (eqtl_id == "SKIP_EQTL") {
                error "FATAL: a TOM network is set but 'eqtl_tissue_file' is not. The nMAGMA " +
                      "co-expression step expands eQTL SNPs across co-expressed genes, so it needs an " +
                      "eQTL mapping on the same row.\nOffending row: ${row}"
            }
            tom_file   = file(tom_given ? tom_pairs_path : tom_expr_path, checkIfExists: true)
            tom_base   = tom_file.simpleName
            // Threshold and beta only apply to SNP2GENE_TOM_NETWORK
            if (tom_given) {
                warnOrphans(row, pheno, ['tom_threshold', 'tom_beta'], "'tom_expression_file' (a given pairs file is used as is)")
            }
            tom_thresh = tom_given ? "" : (row.tom_threshold?.toString()?.trim() ?: params.tom_threshold.toString())
            tom_beta   = tom_given ? "" : (row.tom_beta?.toString()?.trim() ?: "")
            // TOM is deduplicated apart from the TOM x eQTL propagation
            def tom_sig = sigOf(mode: tom_given ? 'pairs' : 'expression', file: canonicalPath(tom_file),
                                threshold: tom_thresh, beta: tom_beta)
            tom_id      = sigId('tom', tom_sig)
            def tommap_sig = sigOf(tom: tom_id, eqtl: eqtl_id)
            tommap_id   = sigId('tommap', tommap_sig)
            sigs << [ tom_id, tom_sig ] << [ tommap_id, tommap_sig ]
        } else {
            warnOrphans(row, pheno, ['tom_threshold', 'tom_beta'], "'tom_expression_file' or 'tom_pairs_file'")
        }

        if (!has_pos && eqtl_id == "SKIP_EQTL" && hic_id == "SKIP_HIC") {
            error "FATAL: Row '${pheno}' has no SNP-to-gene mapping. Set pos_window_up and pos_window_down, " +
                  "eqtl_tissue_file and/or hic_path."
        }

        // PascalX native scores window-only rows with one symmetric --window (= pos_window_up)
        if (params.run_pascalx && params.pascalx_mode == 'native' && has_pos && eqtl_id == "SKIP_EQTL" &&
            hic_id == "SKIP_HIC" && pos_window_up != pos_window_down) {
            error "FATAL: Row '${pheno}': --pascalx_mode native scores a symmetric window, but pos_window_up is " +
                  "${pos_window_up} and pos_window_down ${pos_window_down}. Use --pascalx_mode mapping " +
                  "(scores the pipeline's strand-aware window) or equal windows."
        }

        // VEGAS2 scores window-only rows with one symmetric window (vegas2v2 ignores strand)
        if (params.run_vegas2 && has_pos && eqtl_id == "SKIP_EQTL" && hic_id == "SKIP_HIC" &&
            tommap_id == "SKIP_TOM" && pos_window_up != pos_window_down) {
            error "FATAL: Row '${pheno}': --run_vegas2 scores a symmetric window, but pos_window_up is " +
                  "${pos_window_up} and pos_window_down ${pos_window_down}. Use equal windows."
        }

        // --- Gene list: score only these genes (merged .annot, PascalX, VEGAS2) ---
        // The mappings use the full GTF; the list filters when they are merged, so it is part
        // of the merge_ id. Only a set list goes into the signature, so ids of rows without one
        // stay as they were
        def score_genes_path = row.score_genes?.toString()?.trim() ?: ''
        def score_genes_file = score_genes_path ? file(score_genes_path, checkIfExists: true) : null
        def genes_meta       = score_genes_file ? [ score_genes_file: canonicalPath(score_genes_file) ] : [:]

        def mapping_sig = sigOf([ pos: pos_id, eqtl: eqtl_id, hic: hic_id, tom: tommap_id ] +
                                (score_genes_file ? [ genes: canonicalPath(score_genes_file) ] : [:]))
        def mapping_id  = sigId('merge', mapping_sig)
        def magma_sig   = sigOf(trait: pheno, gwas: gwas_files.collect { f -> canonicalPath(f) }.join(';'),
                                n: ns.join(';'), mapping: mapping_id)
        def magma_id    = sigId('magma', magma_sig)
        sigs << [ mapping_id, mapping_sig ] << [ magma_id, magma_sig ]

        return [
            pheno:          pheno,
            is_meta:        is_meta,
            ns:             ns,
            gwas_keys:      gwas_keys,
            meta_pos:       [ id: pos_id, up: has_pos ? pos_window_up : '0', down: has_pos ? pos_window_down : '0' ],
            meta_eqtl:      [ id: eqtl_id, tissue: eqtl_base, pval: pval, tss: tss ],
            meta_hic:       [ id: hic_id, hic: hic_base, dist: h_dist, score: h_score, up: h_up, down: h_down, res: h_res ] +
                            (h_anchor ? [ anchor: h_anchor ] : [:]),
            meta_tom:       [ id: tom_id, expr: tom_base, threshold: tom_thresh, beta: tom_beta, given: tom_given ],
            meta_tom_map:   (tommap_id == "SKIP_TOM"
                              ? [ id: "SKIP_TOM", tom_id: "SKIP_TOM", eqtl_id: "SKIP_TOM" ]
                              : [ id: tommap_id, tom_id: tom_id, eqtl_id: eqtl_id ]),
            meta_merge:     [ mapping_id: mapping_id, pos_id: pos_id, eqtl_id: eqtl_id, hic_id: hic_id,
                              tommap_id: tommap_id ] + genes_meta,
            meta_magma:     [ id: magma_id, trait_id: pheno, mapping_id: mapping_id, num_samples: num_samples,
                              gwas_key: is_meta ? '' : gwas_keys[0],
                              pos_id: pos_id, pos_up: has_pos ? pos_window_up : '', pos_down: has_pos ? pos_window_down : '',
                              eqtl_id: eqtl_id, eqtl_tissue: eqtl_base, eqtl_pval: pval, eqtl_tss: tss,
                              hic_id: hic_id, hic_file: hic_base, hic_dist: h_dist, hic_score: h_score,
                              hic_up: h_up, hic_down: h_down, hic_res: h_res,
                              tom_id: tommap_id, tom_expr: tom_base, tom_threshold: tom_thresh, tom_beta: tom_beta ] +
                            (h_anchor ? [ hic_anchor: h_anchor ] : [:]) +
                            // score_genes: list name for the manifest / report labels; the file
                            // (score_genes_file) is staged by PascalX and VEGAS2
                            (score_genes_file ? [ score_genes: score_genes_file.baseName ] + genes_meta : [:]),
            gwas_files: gwas_files,
            gwas_name: gwas_name,
            sigs:      sigs,
            eqtl_file: eqtl_file,
            hic_file:  hic_file,
            tom_file:  tom_file
        ]
    }

    // Every process reads ch_raw_input, so checkSamplesheet stops before any task starts
    ch_raw_input = ch_parsed_rows.toList().flatMap { rows ->
        def linked = linkMetaParts(rows)
        checkSamplesheet(linked)
        linked
    }

    // One entry per GWAS file: the input of the GWAS converters
    ch_gwas_files                = ch_raw_input
        .flatMap { row -> [ row.gwas_keys, row.gwas_files ].transpose() }
        .map { key, f -> tuple([ id: "gwas_${key}", phenocode: key ], f) }
        .unique()
    ch_positional_mapping_params = ch_raw_input.map { row -> row.meta_pos }.unique()
    ch_eqtl_mapping_params       = ch_raw_input.map { row -> tuple(row.meta_eqtl, row.eqtl_file) }.unique()
    ch_hic_mapping_params        = ch_raw_input.map { row -> tuple(row.meta_hic, row.hic_file) }.unique()
    ch_tom_params                = ch_raw_input.map { row -> tuple(row.meta_tom, row.tom_file) }.unique()
    ch_tom_map_params            = ch_raw_input.map { row -> row.meta_tom_map }.unique()
    ch_merge_params              = ch_raw_input.map { row -> row.meta_merge }.unique()
    ch_magma_params              = ch_raw_input.flatMap { row -> row.scoring_units }.unique()
    ch_meta_requests             = ch_raw_input.map { row -> row.meta_request }.filter { req -> req }.unique()

    // Manifests from the samplesheet (the mapping manifests are written by SNP2GENE)
    // sort: true keeps the -resume cache, otherwise the new mtime re-runs BUILD_REPORT_DATA
    // GWAS name only here, in meta_magma it would change every task hash
    ch_magma_manifest = ch_raw_input
        .map { row -> row.meta_magma + [ gwas: row.gwas_name ] }
        .unique()
        .collect()
        .map { rows -> buildMagmaManifest(rows) }
        .collectFile(name: 'magma_analyses_manifest.csv', storeDir: "${params.outdir}/magma",
                     newLine: true, sort: true)

    // Samplesheet row per analysis for the report order (own file, not a manifest column)
    ch_report_order = ch_parsed_rows.toList()
        .map { rows ->
            (["analysis_id,sheet_row"] + rows.withIndex().collect { r, i -> "${r.meta_magma.id},${i + 1}".toString() })
                .join('\n')
        }
        .collectFile(name: 'report_order.csv', newLine: true, sort: true)

    emit:
    gwas_files          = ch_gwas_files                 // channel: [ [ id, phenocode: gwas_key ], raw GWAS ], one per GWAS file
    positional_params   = ch_positional_mapping_params  // channel: meta_pos
    eqtl_params         = ch_eqtl_mapping_params        // channel: [ meta_eqtl, eQTL file ]
    hic_params          = ch_hic_mapping_params         // channel: [ meta_hic, Hi-C file ]
    tom_params          = ch_tom_params                 // channel: [ meta_tom, expression or pairs file ]
    tom_map_params      = ch_tom_map_params             // channel: meta_tom_map
    merge_params        = ch_merge_params               // channel: meta_merge
    scoring_params      = ch_magma_params               // channel: meta_magma of every scoring unit (rows and meta parts)
    meta_requests       = ch_meta_requests              // channel: [ hash, meta, parts ] per multi-GWAS row
    magma_manifest      = ch_magma_manifest             // channel: magma_analyses_manifest.csv
    report_order        = ch_report_order               // channel: report_order.csv
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Checks across parameters, before the workflow starts. Types, enums (--pascalx_mode) and
// patterns (--baseline_methods) are checked by the schema; input files where the workflow
// loads them (file(..., checkIfExists: true), bfileTrio() for --bfile_prefix, only when needed)
//
def validateInputParameters() {
    // Replaced by the samplesheet column score_genes (2026-12-01), so each row can have its own list
    if (params.containsKey('score_genes') && params.score_genes) {
        error("FATAL: --score_genes was replaced by the samplesheet column 'score_genes' (one gene list " +
              "per row). Move the path into that column of every row it applies to.")
    }
    // Replaced by --bfile_prefix (2026-12-25), which names the panel's files directly
    if (params.containsKey('bfile_dir') && params.bfile_dir) {
        error("FATAL: --bfile_dir was replaced by --bfile_prefix. Give the panel's path without extension, " +
              "e.g. --bfile_prefix ${params.bfile_dir}/EUR for ${params.bfile_dir}/EUR.bed/.bim/.fam.")
    }
    // Every samplesheet row needs a SNP-to-gene mapping: panel SNPs (.bim, by default
    // <bfile_prefix>.bim) and genes (GTF)
    if (!(params.bim_file || params.bfile_prefix) || !params.gtf_file) {
        error("FATAL: --bfile_prefix (or --bim_file) and --gtf_file must be provided for the SNP-to-gene mapping.")
    }
    // fastBAT and mBAT are parts of mBAT-combo
    def run_mbat_task = params.run_mbat_combo || params.run_fastbat || params.run_mbat
    if (!params.run_magma && !params.baseline_methods && !params.run_pascalx && !run_mbat_task && !params.run_vegas2) {
        error("FATAL: At least one gene-scoring method must be enabled. Set --run_magma, --baseline_methods, " +
              "--run_pascalx, --run_mbat_combo, --run_mbat, --run_fastbat or --run_vegas2.")
    }
}

//
// Generate methods description for MultiQC
//
// The tools of CITATIONS.md that this run used. Scoring tools follow their run_* switch;
// the mapping tools depend on the samplesheet columns, which are not known here, so they
// are always listed (mapping: true) under their own "depending on the mappings" sentence.
def doiLink(d) {
    return "doi: <a href='https://doi.org/${d}'>${d}</a>"
}

def toolReferences() {
    def mbat_combo = params.run_mbat_combo as boolean
    def vegas2     = params.run_vegas2 as boolean
    return [
        [use: true, cite: "MAGMA (de Leeuw et al. 2015)",
            ref: "de Leeuw, C. A., Mooij, J. M., Heskes, T., & Posthuma, D. (2015). MAGMA: Generalized gene-set analysis of GWAS data. PLOS Computational Biology, 11(4), e1004219. ${doiLink('10.1371/journal.pcbi.1004219')}"],
        [use: params.run_pascalx as boolean, cite: "PascalX (Krefl et al. 2023)",
            ref: "Krefl, D., Brandulas Cammarata, A., & Bergmann, S. (2023). PascalX: a Python library for GWAS gene and pathway enrichment tests. Bioinformatics, 39(5), btad296. ${doiLink('10.1093/bioinformatics/btad296')}"],
        [use: mbat_combo || params.run_fastbat, cite: "fastBAT (Bakshi et al. 2016)",
            ref: "Bakshi, A., Zhu, Z., Vinkhuyzen, A. A. E., Hill, W. D., McRae, A. F., Visscher, P. M., & Yang, J. (2016). Fast set-based association analysis using summary data from GWAS identifies novel gene loci for human complex traits. Scientific Reports, 6, 32894. ${doiLink('10.1038/srep32894')}"],
        [use: mbat_combo || params.run_mbat, cite: "mBAT-combo (Li et al. 2023)",
            ref: "Li, A., Liu, S., Bakshi, A., Jiang, L., Chen, W., Zheng, Z., Sullivan, P. F., Visscher, P. M., Wray, N. R., Yang, J., & Zeng, J. (2023). mBAT-combo: A more powerful test to detect gene-trait associations from GWAS data. American Journal of Human Genetics, 110(1), 30–43. ${doiLink('10.1016/j.ajhg.2022.12.006')}"],
        [use: mbat_combo, cite: "ACAT (Liu et al. 2019)",
            ref: "Liu, Y., Chen, S., Li, Z., Morrison, A. C., Boerwinkle, E., & Lin, X. (2019). ACAT: A fast and powerful p value combination method for rare-variant analysis in sequencing studies. American Journal of Human Genetics, 104(3), 410–421. ${doiLink('10.1016/j.ajhg.2019.01.002')}"],
        [use: vegas2, cite: "VEGAS2 (Mishra & Macgregor 2015)",
            ref: "Mishra, A., & Macgregor, S. (2015). VEGAS2: Software for more flexible gene-based testing. Twin Research and Human Genetics, 18(1), 86–91. ${doiLink('10.1017/thg.2014.79')}"],
        [use: vegas2, cite: "corpcor (Schäfer & Strimmer 2005)",
            ref: "Schäfer, J., & Strimmer, K. (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. Statistical Applications in Genetics and Molecular Biology, 4, Article32. ${doiLink('10.2202/1544-6115.1175')}"],
        [use: vegas2, cite: "mvtnorm (Genz & Bretz 2009)",
            ref: "Genz, A., & Bretz, F. (2009). Computation of Multivariate Normal and t Probabilities. Lecture Notes in Statistics, 195. Springer. ${doiLink('10.1007/978-3-642-01689-9')}"],
        [use: params.run_pascalx || vegas2, cite: "PLINK (Chang et al. 2015)",
            ref: "Chang, C. C., Chow, C. C., Tellier, L. C., Vattikuti, S., Purcell, S. M., & Lee, J. J. (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. GigaScience, 4, 7. ${doiLink('10.1186/s13742-015-0047-8')}"],
        [use: true, cite: "NumPy (Harris et al. 2020)",
            ref: "Harris, C. R., Millman, K. J., van der Walt, S. J., Gommers, R., Virtanen, P., Cournapeau, D., et al. (2020). Array programming with NumPy. Nature, 585(7825), 357–362. ${doiLink('10.1038/s41586-020-2649-2')}"],
        [use: true, cite: "SciPy (Virtanen et al. 2020)",
            ref: "Virtanen, P., Gommers, R., Oliphant, T. E., Haberland, M., Reddy, T., Cournapeau, D., et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. Nature Methods, 17(3), 261–272. ${doiLink('10.1038/s41592-019-0686-2')}"],
        [use: true, cite: "pandas (McKinney 2010)",
            ref: "McKinney, W. (2010). Data structures for statistical computing in Python. Proceedings of the 9th Python in Science Conference, 56–61. ${doiLink('10.25080/Majora-92bf1922-00a')}"],
        [use: true, cite: "MultiQC (Ewels et al. 2016)",
            ref: "Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048. ${doiLink('10.1093/bioinformatics/btw354')}"],
        [use: true, mapping: true, cite: "H-MAGMA (Sey et al. 2020) for Hi-C mapping",
            ref: "Sey, N. Y. A., Hu, B., Mah, W., Fauni, H., McAfee, J. C., Rajarajan, P., Brennand, K. J., Akbarian, S., & Won, H. (2020). A computational tool (H-MAGMA) for improved prediction of brain-disorder risk genes by incorporating brain chromatin interaction profiles. Nature Neuroscience, 23(4), 583–593. ${doiLink('10.1038/s41593-020-0603-0')}"],
        [use: true, mapping: true, cite: "cooler (Abdennur & Mirny 2020) for .cool/.mcool Hi-C files",
            ref: "Abdennur, N., & Mirny, L. A. (2020). Cooler: scalable storage for Hi-C data and other genomically labeled arrays. Bioinformatics, 36(1), 311–316. ${doiLink('10.1093/bioinformatics/btz540')}"],
        [use: true, mapping: true, cite: "nMAGMA (Yang et al. 2021) for eQTL and co-expression (TOM) mapping",
            ref: "Yang, A., Chen, J., & Zhao, X.-M. (2021). nMAGMA: a network-enhanced method for inferring risk genes from GWAS summary statistics and its application to schizophrenia. Briefings in Bioinformatics, 22(4), bbaa298. ${doiLink('10.1093/bib/bbaa298')}"],
        [use: true, mapping: true, cite: "PyWGCNA (Rezaie et al. 2023)",
            ref: "Rezaie, N., Reese, F., & Mortazavi, A. (2023). PyWGCNA: a Python package for weighted gene co-expression network analysis. Bioinformatics, 39(7), btad415. ${doiLink('10.1093/bioinformatics/btad415')}"],
    ].findAll { t -> t.use }
}

def toolCitationText() {
    def tools    = toolReferences()
    def scoring  = tools.findAll { t -> !t.mapping }.collect { t -> t.cite }
    def mappings = tools.findAll { t -> t.mapping }.collect { t -> t.cite }
    return "Tools used in the workflow included: ${scoring.join(', ')}. " +
        "Depending on the SNP-to-gene mappings in the samplesheet, the workflow also used ${mappings.join(', ')}."
}

def toolBibliographyText() {
    return toolReferences().collect { t -> "<li>${t.ref}</li>" }.join(' ')
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SAMPLESHEET FUNCTIONS (PARSE_SAMPLESHEET)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Samplesheet list cell -> list of strings: "[a,b]", "a;b", "a,b" or a single "a"
def parseList(value) {
    def s = value?.toString()?.trim() ?: ''
    if (s.startsWith('[') && s.endsWith(']')) {
        s = s.substring(1, s.length() - 1)
    }
    return s.split(/[,;]/).collect { v -> v.trim() }.findAll { v -> v }
}

// GWAS file name without its data extensions, e.g. "clozuk_pgc2.meta.sumstats"
def gwasBaseName(f) {
    return f.name.replaceAll(/(\.(txt|tsv|csv|tbl))?(\.gz)?$/, '')
}

// Absolute path of a file, the identity of an input file in every id
def canonicalPath(f) {
    return f.toUriString()
}

// Signature of a step: every setting by name, empty ones explicit, so that no two
// different settings give the same string (docs/usage.md#analysis-ids)
def sigOf(Map fields) {
    return fields.collect { k, v ->
        def val = v == null ? '' : v.toString().trim()
        "${k}=${val == '' ? '<none>' : val}"
    }.join('|').toString()
}

// "<prefix>_<first 12 hex digits of md5(signature)>"; checkSamplesheet() stops on a collision
def sigId(prefix, sig) {
    return "${prefix}_${sig.toString().md5().substring(0, 12)}".toString()
}

// Stable key of a GWAS file: name plus hash of its full path
def gwasKey(f) {
    return "${safeName(gwasBaseName(f))}_${canonicalPath(f).md5().substring(0, 12)}".toString()
}

// "<tool>_<hash>" ids, the tool never contains '_'
// One .ma per GWAS file and sample size, shared by all mappings of that GWAS
def maSig(m) { return sigOf(gwas: m.gwas_key, n: m.num_samples) }
def maId(m) { return sigId('ma', maSig(m)) }
// <tool>_<hash>: split at the last '_', the hash (12 hex characters) has none, the tool may (mbat_combo)
def idTool(id) { return id.toString().substring(0, id.toString().lastIndexOf('_')) }
def idHash(id) { return id.toString().substring(id.toString().lastIndexOf('_') + 1) }


// Settings without their mapping are ignored; say so instead of dropping them silently
def warnOrphans(row, pheno, cols, needs) {
    def set_cols = cols.findAll { c -> row[c]?.toString()?.trim() }
    if (set_cols) {
        log.warn "Row '${pheno}': ${set_cols.join(', ')} set without ${needs}; ignored."
    }
}

// GWAS file paths of a parsed row
def gwasPaths(r) { return r.gwas_files.collect { f -> f.toString() } }

// Cross-row checks on the rows from linkMetaParts(); per-row checks happen while parsing
def checkSamplesheet(rows) {
    def problems = []

    // One id, one set of settings. Ids are 12-digit hashes, so a clash is a hash collision
    def sigs = rows.collectMany { r ->
        r.sigs + r.scoring_units.collect { u -> [ maId(u), maSig(u) ] } +
            r.scoring_units.findAll { u -> u.meta_part }.collect { u -> [ u.id, u.part_sig ] }
    }
    sigs.groupBy { e -> e[0] }.each { id, entries ->
        def variants = entries.collect { e -> e[1] }.unique()
        if (variants.size() > 1) {
            problems << "id ${id} stands for different settings (hash collision): ${variants.join(' / ')}. " +
                        "Please report this; renaming one of the files avoids it."
        }
    }
    // Same trait, sample sizes and mapping must be the same GWAS: the report keys
    // results by trait, tool and mapping
    rows.groupBy { r -> "${r.pheno}|${r.ns}|${r.meta_magma.mapping_id}".toString() }.each { _k, group ->
        def variants = group.collect { r -> "'${r.gwas_name}' = ${gwasPaths(r).collect { f -> f.tokenize('/')[-1] }}" }.unique()
        if (variants.size() > 1) {
            problems << "Rows '${group[0].pheno}' with the same sample sizes ${group[0].ns} and mapping " +
                        "describe different GWAS: ${variants.join('; ')}. Check gwas_file and num_samples of these rows."
        }
    }
    // One file set, one label
    rows.groupBy { r -> gwasPaths(r) }.each { fs, group ->
        def labels = group.collect { r -> r.gwas_name }.unique()
        if (labels.size() > 1) {
            problems << "The GWAS file(s) ${fs.collect { f -> f.tokenize('/')[-1] }} carry several gwas_label values: " +
                        "${labels.join(', ')}."
        }
    }
    // One label, one file set
    rows.groupBy { r -> r.gwas_name }.each { label, group ->
        def sets = group.collect { r -> gwasPaths(r) }.unique()
        if (sets.size() > 1) {
            problems << "gwas_label '${label}' is used for different GWAS file sets: " +
                        "${sets.collect { s -> s.collect { f -> f.tokenize('/')[-1] } }.join('; ')}."
        }
    }
    if (problems) {
        error "FATAL: the samplesheet is inconsistent:\n  - " + problems.unique().join('\n  - ')
    }

    // Duplicate rows only warn
    def dups = rows.countBy { r -> "${r.meta_magma.id}|${r.gwas_name}".toString() }.findAll { _k, n -> n > 1 }
    if (dups) {
        def names = rows.findAll { r -> dups.containsKey("${r.meta_magma.id}|${r.gwas_name}".toString()) }
            .collect { r -> "${r.pheno} (${r.gwas_name})" }.unique()
        log.warn "Samplesheet rows listed more than once (run once): ${names.join(', ')}"
    }
}

// Multi-GWAS rows score each GWAS as a part; a part equal to a single-GWAS row reuses its run.
// A part's id depends only on GWAS file, sample size and mapping, so meta rows that share a
// study share its part, and parts of different studies never share an id
def linkMetaParts(rows) {
    def singles = [:]
    rows.findAll { r -> !r.is_meta }.each { r ->
        singles["${r.gwas_keys[0]}|${r.ns[0]}|${r.meta_magma.mapping_id}".toString()] = r.meta_magma
    }
    def generated = [:]     // part id -> part, the first row's copy is used by all
    return rows.collect { r ->
        if (!r.is_meta) {
            return r + [ scoring_units: [ r.meta_magma ], meta_request: null ]
        }
        def units = []
        def parts = []
        r.gwas_keys.eachWithIndex { key, i ->
            def n      = r.ns[i]
            def mid    = r.meta_magma.mapping_id
            def shared = singles["${key}|${n}|${mid}".toString()]
            def part   = shared
            if (!shared) {
                def psig = sigOf(part: 'meta', gwas: canonicalPath(r.gwas_files[i]), n: n, mapping: mid)
                def pid  = sigId('magma', psig)
                part = generated[pid] ?: r.meta_magma + [
                    id:          pid,
                    trait_id:    "${r.pheno}__part${i + 1}".toString(),
                    num_samples: n,
                    gwas_key:    key,
                    meta_part:   true,
                    part_sig:    psig ]
                generated[pid] = part
                units << part
            }
            parts << idHash(part.id)
        }
        return r + [ scoring_units: units,
                     meta_request:  [ hash: idHash(r.meta_magma.id), meta: r.meta_magma, parts: parts ] ]
    }
}

// MAGMA manifest CSV with only the columns that have a value in some row
def buildMagmaManifest(rows) {
    def headers = ["id", "trait_id", "gwas", "gwas_key", "num_samples", "mapping_id",
                   "pos_up", "pos_down",
                   "eqtl_tissue", "eqtl_pval", "eqtl_tss",
                   "hic_file", "hic_dist", "hic_score", "hic_up", "hic_down", "hic_res", "hic_anchor",
                   "tom_expr", "tom_threshold", "tom_beta", "score_genes"]
    def active = headers.findAll { h -> rows.any { r -> isValidManifestValue(r[h]) } }
    // Sorted, so the content is stable across runs and -resume keeps it
    def lines  = [active.join(',')] + rows.collect { r ->
        active.collect { h -> isValidManifestValue(r[h]) ? csvField(r[h]) : '' }.join(',')
    }.sort()
    return lines.join('\n')
}

// CSV field, quoted when it holds a comma, quote or line break
def csvField(v) {
    def s = v.toString()
    return (s ==~ /(?s).*[",\r\n].*/) ? '"' + s.replace('"', '""') + '"' : s
}

def isValidManifestValue(v) {
    v != null && v.toString().trim() != '' && v != 'NONE' && !v.toString().startsWith('SKIP_')
}

// Safe for ids and file names
def safeName(s) {
    return s.toString().replaceAll('[^0-9A-Za-z._+-]', '_')
}
