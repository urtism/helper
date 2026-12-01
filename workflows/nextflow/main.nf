nextflow.enable.dsl = 2

include { ALIGNMENT } from './modules/alignment'
include { PREPROCESSING } from './modules/preprocessing'
include { PREALIGNMENT } from './modules/prealignment'
include { VARIANTCALLING } from './modules/variantcalling'
include { POSTPROCESSING } from './modules/postprocessing'
include { ANNOTATION } from './modules/annotation'
include { POSTANNOTATION } from './modules/postannotation'


def loadJson(String path) {
    if (!path) {
        return [:]
    }
    return new groovy.json.JsonSlurper().parse(new File(path))
}


def bamIndexPath(String bamPath) {
    def candidates = ["${bamPath}.bai", bamPath.replaceFirst(/\.bam$/, '.bai')].unique()
    return candidates.find { new File(it).isFile() } ?: candidates[0]
}


process INIT_RUN_INFRA {
    tag 'run-infrastructure'

    input:
    val workflow_steps

    output:
    path "run.infrastructure.ready", emit: ready

    script:
    def step_dir_names = [
        prealignment: 'PREALIGNMENT',
        alignment: 'ALIGNMENT',
        preprocessing: 'PREPROCESSING',
        variantcalling: 'VARIANTCALLING',
        cnvcalling: 'CNVCALLING',
        postprocessing: 'POSTPROCESSING',
        variant_annotation: 'ANNOTATION',
        cnv_annotation: 'ANNOTATION',
        annotation: 'ANNOTATION',
        postannotation: 'POSTANNOTATION',
    ]
    def step_dirs = workflow_steps.collect { step -> step_dir_names[step.toString()] ?: step.toString().toUpperCase() }.unique()
    def output_dirs = step_dirs ? step_dirs.collect { "${params.outdir}/${it}" }.join(' ') : ''
    def log_dirs = step_dirs ? step_dirs.collect { "${params.outdir}/LOGS/${it}/samples" }.join(' ') : ''
    def plan_rows = workflow_steps.withIndex().collect { step, index ->
        def step_dir = step_dir_names[step.toString()] ?: step.toString().toUpperCase()
        "${index + 1}\t${step}\tplanned\t${params.outdir}/${step_dir}\t${params.outdir}/LOGS/${step_dir}"
    }.join('\n')
    """
    mkdir -p ${params.outdir} ${params.outdir}/LOGS ${params.outdir}/TMP ${params.outdir}/MANIFEST ${params.outdir}/REPORTS
    if [ -n "${output_dirs}" ]; then mkdir -p ${output_dirs}; fi
    if [ -n "${log_dirs}" ]; then mkdir -p ${log_dirs}; fi
    {
        echo "step=init"
        echo "generated=\$(date -Is)"
        echo "outdir=${params.outdir}"
        echo "workflow=${workflow_steps.join(',')}"
    } > ${params.outdir}/LOGS/run.infrastructure.log
    {
        printf "order\\tstep\\tstatus\\toutput_dir\\tlog_dir\\n"
        cat <<'HELPER_WORKFLOW_PLAN'
${plan_rows}
HELPER_WORKFLOW_PLAN
    } > ${params.outdir}/LOGS/workflow.plan.tsv
    touch run.infrastructure.ready
    """
}

workflow {
    if (!params.manifest) {
        error 'Missing required parameter: --manifest'
    }
    if (!params.pipeline) {
        error 'Missing required parameter: --pipeline'
    }
    if (!params.tools) {
        error 'Missing required parameter: --tools'
    }

    pipeline_config = loadJson(params.pipeline)
    tools_config = loadJson(params.tools)
    run_config = loadJson(params.run_config)
    workflow_steps = run_config.workflow ?: pipeline_config.workflow ?: []
    restart_from_step = (params.restart_from_step ?: '').toString()
    forced_restart_steps = (params.restart_steps ?: '').toString().tokenize(',') as Set
    prealignment_restart_token = forced_restart_steps.contains('prealignment') ? params.restart_token.toString() : ''
    alignment_restart_token = forced_restart_steps.contains('alignment') ? params.restart_token.toString() : ''
    preprocessing_restart_token = forced_restart_steps.contains('preprocessing') ? params.restart_token.toString() : ''
    variantcalling_restart_token = forced_restart_steps.contains('variantcalling') ? params.restart_token.toString() : ''
    postprocessing_restart_token = forced_restart_steps.contains('postprocessing') ? params.restart_token.toString() : ''
    annotation_restart_token = forced_restart_steps.contains('annotation') ? params.restart_token.toString() : ''
    postannotation_restart_token = forced_restart_steps.contains('postannotation') ? params.restart_token.toString() : ''
    reference_version = pipeline_config.reference_version ?: run_config.reference_version
    reference_fasta_path = params.reference_fasta ?: run_config.reference_fasta ?: tools_config[reference_version]?.fasta

    if (!reference_fasta_path && workflow_steps.contains('alignment')) {
        error 'Alignment requires --reference_fasta or a reference fasta in tools/pipeline config'
    }

    samples_ch = Channel
        .fromPath(params.manifest)
        .splitCsv(header: true, sep: '\t')
        .map { row -> row.collectEntries { key, value -> [key, value ?: ''] } }

    reference_fasta = reference_fasta_path ?: ''

    INIT_RUN_INFRA(workflow_steps)

    if (workflow_steps.contains('prealignment')) {
        PREALIGNMENT(samples_ch, pipeline_config, tools_config, INIT_RUN_INFRA.out.ready, prealignment_restart_token)
        PREALIGNMENT.out.statuses.view { item -> "prealigned\t${item[0]}\t${item[1]}\t${item[2]}" }
        alignment_samples = PREALIGNMENT.out.reads
        alignment_ready = PREALIGNMENT.out.ready
    } else if (restart_from_step == 'alignment' && run_config.entry_step != 'alignment' && (pipeline_config.prealignment?.workflow ?: []).contains('trim_adapters')) {
        alignment_samples = samples_ch.map { row ->
            def trimmed_dir = "${params.outdir}/PREALIGNMENT/trimmed"
            row + [
                fastq_r1: file("${trimmed_dir}/${row.sample_name}.R1.trim.fastq.gz", checkIfExists: true),
                fastq_r2: file("${trimmed_dir}/${row.sample_name}.R2.trim.fastq.gz", checkIfExists: true),
            ]
        }
        alignment_ready = INIT_RUN_INFRA.out.ready
    } else {
        alignment_samples = samples_ch
        alignment_ready = INIT_RUN_INFRA.out.ready
    }

    if (workflow_steps.contains('alignment')) {
        ALIGNMENT(alignment_samples, pipeline_config, tools_config, reference_fasta, alignment_ready, alignment_restart_token)
        ALIGNMENT.out.bams.view { item -> "aligned\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
        preprocessing_ready = ALIGNMENT.out.ready
    } else {
        preprocessing_ready = INIT_RUN_INFRA.out.ready
    }

    if (workflow_steps.contains('preprocessing')) {
        if (workflow_steps.contains('alignment')) {
            preprocessing_input_bams = ALIGNMENT.out.bams
        } else if (restart_from_step == 'preprocessing' && run_config.entry_step != 'preprocessing') {
            preprocessing_input_bams = samples_ch.map { row ->
                def bam_path = "${params.outdir}/ALIGNMENT/${row.sample_name}.sort.bam"
                tuple(
                    row.sample_id,
                    row.role,
                    row.sample_name,
                    file(bam_path, checkIfExists: true),
                    file("${bam_path}.bai", checkIfExists: true),
                )
            }
        } else {
            preprocessing_input_bams = samples_ch
                .filter { row -> row.bam }
                .map { row -> tuple(row.sample_id, row.role, row.sample_name, file(row.bam), '') }
        }
        PREPROCESSING(preprocessing_input_bams, pipeline_config, tools_config, reference_fasta, preprocessing_ready, preprocessing_restart_token)
        PREPROCESSING.out.bams.view { item -> "preprocessed\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
        variantcalling_input_bams = PREPROCESSING.out.bams
        variantcalling_ready = PREPROCESSING.out.ready
    } else if (workflow_steps.contains('alignment')) {
        variantcalling_input_bams = ALIGNMENT.out.bams
        variantcalling_ready = ALIGNMENT.out.ready
    } else if (restart_from_step == 'variantcalling' && run_config.entry_step != 'variantcalling') {
        variantcalling_input_bams = samples_ch.map { row ->
            def bam_path = "${params.outdir}/PREPROCESSING/${row.sample_name}.preprocessed.bam"
            tuple(
                row.sample_id,
                row.role,
                row.sample_name,
                file(bam_path, checkIfExists: true),
                file("${bam_path}.bai", checkIfExists: true),
            )
        }
        variantcalling_ready = INIT_RUN_INFRA.out.ready
    } else {
        variantcalling_input_bams = samples_ch
            .filter { row -> row.bam }
            .map { row -> tuple(
                row.sample_id,
                row.role,
                row.sample_name,
                file(row.bam),
                file(bamIndexPath(row.bam), checkIfExists: true),
            ) }
        variantcalling_ready = INIT_RUN_INFRA.out.ready
    }

    if (workflow_steps.contains('variantcalling')) {
        VARIANTCALLING(variantcalling_input_bams, pipeline_config, tools_config, run_config, reference_fasta, variantcalling_ready, variantcalling_restart_token)
        VARIANTCALLING.out.vcfs.view { item -> "variantcalled\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
        VARIANTCALLING.out.caller_vcfs.view { item -> "caller_vcf\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}\t${item[4]}" }
        postprocessing_input_variants = VARIANTCALLING.out.caller_vcfs
        postprocessing_ready = VARIANTCALLING.out.ready
    } else if (restart_from_step == 'postprocessing' && run_config.entry_step != 'postprocessing') {
        configured_callers = (pipeline_config.variantcalling?.tools ?: []).collect { tool ->
            def upper = tool.toString().toUpperCase()
            upper.startsWith('GATK') ? 'GATK' : (upper.startsWith('DEEPVARIANT') ? 'DEEPVARIANT' : (upper.startsWith('FREEBAYES') ? 'FREEBAYES' : ''))
        }.findAll { it } as Set
        postprocessing_input_variants = Channel
            .fromPath("${params.outdir}/VARIANTCALLING/*.vcf", checkIfExists: true)
            .map { vcf ->
                def match = (vcf.name =~ /^(.*)\.(GATK|DeepVariant|Freebayes|Mutect2)\.vcf$/)
                if (!match.matches()) {
                    return null
                }
                def sample_name = match[0][1]
                def caller = match[0][2].toUpperCase()
                tuple(sample_name, 'input', sample_name, caller, vcf)
            }
            .filter { item -> item && (configured_callers.contains(item[3]) || item[3] == 'MUTECT2') }
        postprocessing_ready = INIT_RUN_INFRA.out.ready
    } else {
        postprocessing_input_variants = samples_ch
            .filter { row -> row.merged_vcf }
            .map { row -> tuple(row.sample_id, row.role, row.sample_name, 'INPUT', file(row.merged_vcf)) }
        postprocessing_ready = INIT_RUN_INFRA.out.ready
    }

    if (workflow_steps.contains('postprocessing')) {
        POSTPROCESSING(postprocessing_input_variants, pipeline_config, tools_config, reference_fasta, postprocessing_ready, postprocessing_restart_token)
        POSTPROCESSING.out.variants.view { item -> "postprocessed\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}\t${item[4]}" }
        annotation_input_variants = POSTPROCESSING.out.variants.map { sample_id, role, sample_name, vcf, tsv -> tuple(sample_id, role, sample_name, vcf) }
        annotation_ready = POSTPROCESSING.out.ready
    } else if (workflow_steps.contains('variantcalling')) {
        annotation_input_variants = VARIANTCALLING.out.vcfs
        annotation_ready = VARIANTCALLING.out.ready
    } else if (restart_from_step == 'annotation' && run_config.entry_step != 'annotation') {
        annotation_input_variants = samples_ch.map { row ->
            tuple(
                row.sample_id,
                row.role,
                row.sample_name,
                file("${params.outdir}/POSTPROCESSING/${row.sample_name}.postprocessed.vcf", checkIfExists: true),
            )
        }
        annotation_ready = INIT_RUN_INFRA.out.ready
    } else {
        annotation_input_variants = samples_ch
            .filter { row -> row.merged_vcf }
            .map { row -> tuple(row.sample_id, row.role, row.sample_name, file(row.merged_vcf)) }
        annotation_ready = INIT_RUN_INFRA.out.ready
    }

    if (workflow_steps.contains('annotation')) {
        ANNOTATION(annotation_input_variants, pipeline_config, tools_config, run_config, annotation_ready, annotation_restart_token)
        ANNOTATION.out.variants.view { item -> "annotated\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
        ANNOTATION.out.reports.view { item -> "annotation_report\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
    }

    if (workflow_steps.contains('postannotation')) {
        postannotation_input_vcfs = annotation_input_variants
        postannotation_ready = annotation_ready
        if (workflow_steps.contains('annotation')) {
            postannotation_input_vcfs = ANNOTATION.out.variants
            postannotation_ready = ANNOTATION.out.ready
        } else if (restart_from_step == 'postannotation') {
            def original_steps = pipeline_config.workflow ?: []
            def upstream_dir = original_steps.contains('annotation') ? 'ANNOTATION' : 'POSTPROCESSING'
            def upstream_suffix = upstream_dir == 'ANNOTATION' ? 'annotated' : 'postprocessed'
            if (original_steps.contains('annotation') || original_steps.contains('postprocessing')) {
                postannotation_input_vcfs = samples_ch.map { row ->
                    def vcf = file("${params.outdir}/${upstream_dir}/${row.sample_name}.${upstream_suffix}.vcf", checkIfExists: true)
                    tuple(row.sample_id, row.role, row.sample_name, vcf)
                }
            }
        }
        POSTANNOTATION(postannotation_input_vcfs, pipeline_config, run_config, postannotation_ready, postannotation_restart_token)
        POSTANNOTATION.out.reports.view { item -> "postannotated\t${item[0]}\t${item[1]}\t${item[2]}\t${item[3]}" }
    }

    if (!workflow_steps.any { it in ['prealignment', 'alignment', 'preprocessing', 'variantcalling', 'postprocessing', 'annotation', 'postannotation'] }) {
        samples_ch.view { row -> "manifest\t${row.sample_id}\t${row.role}\t${row.sample_name}" }
    }
}
