nextflow.enable.dsl = 2

def shellQuote(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

def annotationReportInputs(config, run_config, project_dir) {
    def filter_transcripts = (config.workflow ?: []).contains('filter_by_trs_list')
    def report_args = config.ann_vcf_to_tsv?.args ?: [:]
    def filter_args = filter_transcripts ? (config.filter_by_trs_list?.args ?: [:]) : [:]
    def configured_catalogue = report_args.features_file ?: filter_args.features_file
    def legacy_list = filter_args.tags_file ?: report_args.tags_file
    def default_catalogue = "${project_dir}/../../files/annotation_tsv_features.tsv"
    // Keep custom legacy lists while upgrading the built-in list referenced by old pipelines.
    def features_path = configured_catalogue ?: (
        legacy_list && file(legacy_list).name != 'lista_features_annotazione.list' ? legacy_list : default_catalogue
    )
    def features = file(features_path, checkIfExists: true)
    def transcript_path = filter_transcripts ? run_config.panel_design?.assets?.transcripts_list : null
    def transcripts = transcript_path ? [file(transcript_path, checkIfExists: true)] : []
    def script = file("${project_dir}/../../scripts/postannotation_report.py", checkIfExists: true)
    def helpers = file("${project_dir}/../../scripts/annotation_extractor.py", checkIfExists: true)
    return [script, helpers, features, transcripts]
}

process EXTRACT_ANNOTATION_FEATURES {
    tag "${sample_name}"
    publishDir params.outdir, mode: 'copy', overwrite: true, saveAs: { filename ->
        def step_dir = report_step.toUpperCase()
        filename.endsWith('.annotated.tsv') ? "${step_dir}/${filename}" : "LOGS/${step_dir}/samples/${filename}"
    }

    input:
    tuple val(sample_id), val(role), val(sample_name), path(input_vcf), val(only_case)
    path report_script
    path legacy_helpers
    path features_file
    path transcripts_file
    val report_step
    val restart_token

    output:
    tuple val(sample_id), val(role), val(sample_name), path("${sample_name}.annotated.tsv"), optional: true, emit: reports
    tuple val(sample_id), val(role), val(sample_name), path("${sample_name}.${log_suffix}.log"), path("${sample_name}.${report_step}.status.tsv"), emit: statuses

    script:
    def transcripts_arg = transcripts_file ? "--transcripts-file ${shellQuote(transcripts_file[0])}" : ''
    def filter_arg = only_case && transcripts_file ? '--only-case-filter' : ''
    log_suffix = report_step == 'annotation' ? 'annotation.report' : report_step
    """
    started_at=\$(date -Is)
    sample=${shellQuote(sample_name)}
    input=${shellQuote(input_vcf)}
    log_file="\${sample}.${log_suffix}.log"
    report="\${sample}.annotated.tsv"
    status_file="\${sample}.${report_step}.status.tsv"
    printf 'Extracting FORMAT and annotation fields from %s\\n' "\${input}" > "\${log_file}"
    printf 'Features: %s\\n' ${shellQuote(features_file)} >> "\${log_file}"
    status=completed
    exit_code=0
    python3 ${shellQuote(report_script)} --vcf "\${input}" --sample-name "\${sample}" --features-file ${shellQuote(features_file)} ${transcripts_arg} ${filter_arg} --out "\${report}.tmp" >> "\${log_file}" 2>&1 && mv -- "\${report}.tmp" "\${report}" || {
        exit_code=\$?
        status=failed
        rm -f -- "\${report}.tmp"
        cat -- "\${log_file}" >&2
    }
    printf 'step\\ttool\\tsample_id\\trole\\tsample_name\\tstatus\\texit_code\\tstarted\\tcompleted\\n' > "\${status_file}"
    printf '${report_step}\\tEXTRACT_ANNOTATION_FEATURES\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${shellQuote(sample_id)} ${shellQuote(role)} "\${sample}" "\${status}" "\${exit_code}" "\${started_at}" "\$(date -Is)" >> "\${status_file}"
    """
}

process POSTANNOTATION_ASSERT_SUCCESS {
    publishDir "${params.outdir}/LOGS/POSTANNOTATION", mode: 'copy', overwrite: true

    input:
    path statuses

    output:
    path 'postannotation.step.log'

    script:
    """
    awk 'FNR == 1 && NR > 1 { next } { print }' *.postannotation.status.tsv > postannotation.step.log
    if awk -F '\\t' 'FNR > 1 && \$6 == "failed" { failed = 1 } END { exit !failed }' postannotation.step.log; then
        echo "Post-annotation failed. See results/LOGS/POSTANNOTATION/samples for details." >&2
        exit 1
    fi
    """
}

workflow POSTANNOTATION {
    take:
    annotated_vcfs
    pipeline_config
    run_config
    infra_ready
    restart_token

    main:
    (report_script, legacy_helpers, features, transcripts) = annotationReportInputs(pipeline_config.postannotation ?: [:], run_config, projectDir)
    analysis_types = (run_config.analysis_groups ?: []).collectEntries { group -> [(group.analysis_id): group.analysis_type] }

    ready_vcfs = annotated_vcfs.combine(infra_ready).map { sample_id, role, sample_name, vcf, ready ->
        def organization = analysis_types[sample_id] ?: run_config.sample_organization ?: 'only cases'
        tuple(sample_id, role, sample_name, vcf, organization == 'only cases')
    }
    EXTRACT_ANNOTATION_FEATURES(ready_vcfs, report_script, legacy_helpers, features, transcripts, 'postannotation', restart_token)
    status_files = EXTRACT_ANNOTATION_FEATURES.out.statuses.map { row -> row[4] }.collect().ifEmpty {
        error 'Post-annotation requires at least one annotated VCF'
    }
    POSTANNOTATION_ASSERT_SUCCESS(status_files)

    emit:
    reports = EXTRACT_ANNOTATION_FEATURES.out.reports
}
