nextflow.enable.dsl = 2

include { EXTRACT_ANNOTATION_FEATURES as EXTRACT_ANNOTATION_TSV; annotationReportInputs } from './postannotation'


def shellQuoteVepArg(value) {
    def escaped = value.toString().replace("'", "'\"'\"'")
    return "'${escaped}'"
}


def normalizedVepArgs(toolConfig) {
    def rawArgs = toolConfig.args
    if (rawArgs instanceof List && rawArgs && rawArgs.first().toString().trim() == '{') {
        try {
            def parsed = new groovy.json.JsonSlurper().parseText(rawArgs.collect { it.toString() }.join('\n'))
            if (parsed instanceof Map && parsed.args instanceof List) {
                def tokens = parsed.args.collectMany { item -> item.toString().trim().tokenize() }
                return tokens.collect { shellQuoteVepArg(it) }.join(' ')
            }
        } catch (Exception ignored) {
            // Fall through to the resolved arguments so the task reports the original configuration error.
        }
    }
    return toolConfig.resolved_args ?: ((rawArgs instanceof List ? rawArgs : []).join(' '))
}


process ANNOTATE_VARIANTS {
    tag "${sample_name}"
    cpus { ann_threads }
    memory { ann_ram }
    container { vep_container ?: null }
    containerOptions { vep_container ? '--memory-swap=-1' : '' }
    publishDir "${params.outdir}/ANNOTATION", mode: 'copy', overwrite: true, pattern: '*.annotated.vcf'
    publishDir "${params.outdir}/LOGS/ANNOTATION/samples", mode: 'copy', overwrite: true, pattern: '*.annotation.log'
    publishDir "${params.outdir}/LOGS/ANNOTATION/samples", mode: 'copy', overwrite: true, pattern: '*.annotation.status.tsv', saveAs: { operations.contains('ann_vcf_to_tsv') ? null : it }

    input:
    tuple val(sample_id), val(role), val(sample_name), path(input_vcf, stageAs: 'input/*')
    val ann_threads
    val ann_ram
    val operations
    val vep_path
    val vep_container
    val vep_cache_dir
    val vep_args
    val reference_fasta
    val target_bed
    val gene_list
    val transcripts_list
    val restart_token

    output:
    tuple val(sample_id), val(role), val(sample_name), path("${sample_name}.annotated.vcf"), emit: variants
    tuple val(sample_id), val(role), val(sample_name), path("${sample_name}.annotation.log"), path("${sample_name}.annotation.status.tsv"), emit: statuses

    script:
    def do_vep = operations.contains('vep_annotation') && vep_path
    def vep_cache_args = vep_cache_dir ? "--dir_cache ${vep_cache_dir} --dir_plugins ${vep_cache_dir}/Plugins" : ''
    def fasta_arg = reference_fasta ? "--fasta ${reference_fasta}" : ''
    """
    set +e
    {
        echo "step=annotation"
        echo "sample_id=${sample_id}"
        echo "role=${role}"
        echo "sample_name=${sample_name}"
        echo "threads=${task.cpus}"
        echo "operations=${operations.join(',')}"
        echo "input_vcf=${input_vcf}"
        echo "tool=${vep_path}"
        echo "container=${vep_container}"
        echo "cache_dir=${vep_cache_dir}"
        echo "reference=${reference_fasta}"
        echo "target_bed=${target_bed}"
        echo "gene_list=${gene_list}"
        echo "transcripts_list=${transcripts_list}"
        echo "started=\$(date -Is)"
        echo
    } > ${sample_name}.annotation.log
    started_at=\$(date -Is)
    current_vcf="${input_vcf}"
    exit_code=0

    if [ "${do_vep}" = "true" ]; then
        echo "===== vep_annotation =====" >> ${sample_name}.annotation.log
        echo "command=${vep_path} ${vep_cache_args} --quiet --input_file \${current_vcf} --output_file ${sample_name}.annotated.vcf --warning_file ${sample_name}.vep.warnings.log ${fasta_arg} --vcf --force_overwrite --fork ${task.cpus} ${vep_args}" >> ${sample_name}.annotation.log
        ${vep_path} ${vep_cache_args} --quiet --input_file "\${current_vcf}" --output_file "${sample_name}.annotated.vcf" --warning_file "${sample_name}.vep.warnings.log" ${fasta_arg} --vcf --force_overwrite --fork ${task.cpus} ${vep_args} >> ${sample_name}.annotation.log 2>&1
        exit_code=\$?
        if [ -s "${sample_name}.vep.warnings.log" ]; then
            echo "===== vep_warnings =====" >> ${sample_name}.annotation.log
            cat "${sample_name}.vep.warnings.log" >> ${sample_name}.annotation.log
        fi
        if [ "\${exit_code}" -eq 0 ]; then current_vcf="${sample_name}.annotated.vcf"; fi
    else
        echo "No VEP annotation requested; copying input VCF" >> ${sample_name}.annotation.log
        if [[ "\${current_vcf}" == *.gz ]]; then
            gzip -cd -- "\${current_vcf}" > "${sample_name}.annotated.vcf" 2>> ${sample_name}.annotation.log
        else
            cp "\${current_vcf}" "${sample_name}.annotated.vcf" >> ${sample_name}.annotation.log 2>&1
        fi
        exit_code=\$?
        if [ "\${exit_code}" -eq 0 ]; then current_vcf="${sample_name}.annotated.vcf"; fi
    fi

    completed_at=\$(date -Is)
    if [ "\${exit_code}" -eq 0 ]; then
        status=completed
        echo "completed=\${completed_at}" >> ${sample_name}.annotation.log
    else
        status=failed
        rm -f ${sample_name}.annotated.vcf
        echo "failed=\${completed_at}" >> ${sample_name}.annotation.log
        echo "exit_code=\${exit_code}" >> ${sample_name}.annotation.log
    fi
    printf "step\\ttool\\tsample_id\\trole\\tsample_name\\tstatus\\texit_code\\tstarted\\tcompleted\\n" > ${sample_name}.annotation.status.tsv
    printf "annotation\\tVARIANT_ANNOTATION\\t${sample_id}\\t${role}\\t${sample_name}\\t\${status}\\t\${exit_code}\\t\${started_at}\\t\${completed_at}\\n" >> ${sample_name}.annotation.status.tsv
    exit \${exit_code}
    """
}


process ANNOTATION_STEP_LOG {
    tag 'annotation'
    publishDir "${params.outdir}/LOGS/ANNOTATION", mode: 'copy', overwrite: true

    input:
    path sample_statuses

    output:
    path "annotation.step.log", emit: log

    script:
    """
    {
        echo "step=annotation"
        echo "generated=\$(date -Is)"
        echo "sample_count=\$(ls -1 *.annotation.status.tsv 2>/dev/null | wc -l)"
        echo "completed_count=\$(awk -F '\\t' 'FNR > 1 && \$6 == "completed" { count++ } END { print count + 0 }' *.annotation.status.tsv 2>/dev/null)"
        echo "failed_count=\$(awk -F '\\t' 'FNR > 1 && \$6 == "failed" { count++ } END { print count + 0 }' *.annotation.status.tsv 2>/dev/null)"
        echo
        printf "sample_id\\trole\\tsample_name\\tstatus\\texit_code\\tstarted\\tcompleted\\n"
        for sample_status in *.annotation.status.tsv; do
            [ -e "\${sample_status}" ] || continue
            awk -F '\\t' 'FNR > 1 { printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n", \$3, \$4, \$5, \$6, \$7, \$8, \$9 }' "\${sample_status}"
        done
    } > annotation.step.log
    """
}


process ANNOTATION_ASSERT_SUCCESS {
    tag 'annotation-check'

    input:
    path sample_statuses
    path step_log

    output:
    path "annotation.success", emit: ready

    script:
    """
    failed_count=\$(awk -F '\\t' 'FNR > 1 && \$6 == "failed" { count++ } END { print count + 0 }' *.annotation.status.tsv 2>/dev/null)
    if [ "\${failed_count}" -gt 0 ]; then
        echo "Annotation failed for \${failed_count} sample(s). See ${step_log} and sample status files." >&2
        exit 1
    fi
    touch annotation.success
    """
}


workflow ANNOTATION {
    take:
    variants_ch
    pipeline_config
    tools_config
    run_config
    infra_ready
    restart_token

    main:
    ann_cfg = pipeline_config.annotation ?: [:]
    resolved_cfg = ann_cfg.resolved ?: [:]
    operations = ann_cfg.workflow ?: ['vep_annotation', 'ann_vcf_to_tsv']
    ann_threads = (ann_cfg.threads ?: 1) as int
    ann_ram = ann_cfg.ram ?: '2 GB'
    vep_cfg = ann_cfg.vep_annotation ?: [:]
    vep_tool_name = vep_cfg.tool ?: 'VEP v.95'
    vep_runtime_cfg = tools_config[vep_tool_name] ?: [:]
    vep_container = (vep_runtime_cfg.container instanceof Map ? vep_runtime_cfg.container.image : vep_runtime_cfg.container) ?: resolved_cfg.vep_annotation?.container?.image ?: ''
    vep_path = vep_container ? (vep_runtime_cfg.container_path ?: resolved_cfg.vep_annotation?.container_path ?: 'vep') : (resolved_cfg.vep_annotation?.path ?: vep_runtime_cfg.path ?: '')
    vep_cache_dir = vep_runtime_cfg.cache_dir ?: resolved_cfg.vep_annotation?.cache_dir ?: ''
    vep_tool_cfg = vep_cfg[vep_tool_name] ?: [:]
    vep_args = normalizedVepArgs(vep_tool_cfg ?: [args: vep_cfg.args ?: []])
    panel_design = run_config.panel_design ?: [:]
    panel_assets = resolved_cfg.panel_assets ?: panel_design.assets ?: [:]
    target_bed = panel_assets.target_bed ?: ''
    gene_list = panel_assets.gene_list ?: ''
    transcripts_list = panel_assets.transcripts_list ?: ''

    ready_variants = variants_ch
        .combine(infra_ready)
        .map { sample_id, role, sample_name, vcf, ready -> tuple(sample_id, role, sample_name, vcf) }

    reference_fasta = run_config.reference_fasta ?: tools_config[pipeline_config.reference_version ?: run_config.reference_version]?.fasta ?: ''

    ANNOTATE_VARIANTS(ready_variants, ann_threads, ann_ram, operations, vep_path, vep_container, vep_cache_dir, vep_args, reference_fasta, target_bed, gene_list, transcripts_list, restart_token)
    statuses = ANNOTATE_VARIANTS.out.statuses
    reports = Channel.empty()
    if (operations.contains('ann_vcf_to_tsv')) {
        (report_script, legacy_helpers, features, transcripts) = annotationReportInputs(ann_cfg, run_config, projectDir)
        report_vcfs = ANNOTATE_VARIANTS.out.variants.map { sample_id, role, sample_name, vcf ->
            tuple(sample_id, role, sample_name, vcf, false)
        }
        EXTRACT_ANNOTATION_TSV(report_vcfs, report_script, legacy_helpers, features, transcripts, 'annotation', restart_token)
        statuses = EXTRACT_ANNOTATION_TSV.out.statuses
        reports = EXTRACT_ANNOTATION_TSV.out.reports
    }
    status_files = statuses.map { row -> row[4] }.collect()
    ANNOTATION_STEP_LOG(status_files)
    ANNOTATION_ASSERT_SUCCESS(status_files, ANNOTATION_STEP_LOG.out.log)

    emit:
    variants = ANNOTATE_VARIANTS.out.variants
    statuses = statuses
    reports = reports
    step_log = ANNOTATION_STEP_LOG.out.log
    ready = ANNOTATION_ASSERT_SUCCESS.out.ready
}
