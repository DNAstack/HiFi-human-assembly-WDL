version 1.0

import "assembly_structs.wdl"
import "wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl" as BackendConfiguration
import "de_novo_assembly_sample/de_novo_assembly_sample.wdl" as DeNovoAssemblySample
import "de_novo_assembly_trio/de_novo_assembly_trio.wdl" as DeNovoAssemblyTrio
import "tasks/organize_outputs.wdl" as OrganizeOutputs


workflow de_novo_assembly {
	input {
		Cohort cohort

		Array[ReferenceData] references

		Int? yak_override_mem_gb
		Boolean? trio_low_depth_override

		# Backend configuration
		String backend
		String? zones
		String? aws_spot_queue_arn
		String? aws_on_demand_queue_arn
		String? container_registry

		Boolean preemptible

		String? output_bucket
	}

	String workflow_name = "hifi_human_assembly"
	String workflow_version = "1.0.3"

	call BackendConfiguration.backend_configuration {
		input:
			backend = backend,
			zones = zones,
			aws_spot_queue_arn = aws_spot_queue_arn,
			aws_on_demand_queue_arn = aws_on_demand_queue_arn,
			container_registry = container_registry
	}

	RuntimeAttributes default_runtime_attributes = if preemptible then backend_configuration.spot_runtime_attributes else backend_configuration.on_demand_runtime_attributes

	scatter (sample in cohort.samples) {
		if (sample.run_de_novo_assembly) {
			call DeNovoAssemblySample.de_novo_assembly_sample {
				input:
					sample = sample,
					references = references,
					backend = backend,
					default_runtime_attributes = default_runtime_attributes,
					on_demand_runtime_attributes = backend_configuration.on_demand_runtime_attributes
			}
		}
	}

	if (length(cohort.samples) > 1) {
		if (cohort.run_de_novo_assembly_trio) {
			call DeNovoAssemblyTrio.de_novo_assembly_trio {
				input:
					cohort = cohort,
					references = references,
					yak_override_mem_gb = yak_override_mem_gb,
					trio_low_depth_override = trio_low_depth_override,
					backend = backend,
					default_runtime_attributes = default_runtime_attributes,
					on_demand_runtime_attributes = backend_configuration.on_demand_runtime_attributes
			}
		}
	}

	# Collect file outputs for copying to output_bucket
	scatter (bam in flatten(select_all(de_novo_assembly_sample.merged_bams))) {
		Array[String] sample_merged_bam_files = [bam.data, bam.data_index]
	}
	scatter (vcf in flatten(select_all(de_novo_assembly_sample.paftools_vcfs))) {
		Array[String] sample_paftools_vcf_files = [vcf.data, vcf.data_index]
	}
	scatter (bam in flatten(select_first([de_novo_assembly_trio.merged_bams, []]))) {
		Array[String] trio_merged_bam_files = [bam.data, bam.data_index]
	}
	scatter (vcf in flatten(select_first([de_novo_assembly_trio.paftools_vcfs, []]))) {
		Array[String] trio_paftools_vcf_files = [vcf.data, vcf.data_index]
	}

	if (defined(output_bucket)) {
		Map[String, Array[String]] workflow_outputs_pre_upload = {
			"assembly_noseq_gfas": flatten(select_all(de_novo_assembly_sample.assembly_noseq_gfas)),
			"assembly_lowQ_beds": flatten(select_all(de_novo_assembly_sample.assembly_lowQ_beds)),
			"zipped_assembly_fastas": flatten(select_all(de_novo_assembly_sample.zipped_assembly_fastas)),
			"assembly_stats": flatten(select_all(de_novo_assembly_sample.assembly_stats)),
			"hifiasm_logs": select_all(de_novo_assembly_sample.hifiasm_log),
			"assembly_qc": select_all(de_novo_assembly_sample.assembly_qc),
			"merqury_qvs": select_all(de_novo_assembly_sample.merqury_qv),
			"merqury_logs": select_all(de_novo_assembly_sample.merqury_log),
			"merged_bams": flatten(sample_merged_bam_files),
			"paftools_vcf": flatten(sample_paftools_vcf_files),
			"paftools_vcf_stats": flatten(select_all(de_novo_assembly_sample.paftools_vcf_stats)),
			"trio_assembly_noseq_gfas": flatten(select_first([de_novo_assembly_trio.assembly_noseq_gfas, []])),
			"trio_assembly_lowQ_beds": flatten(select_first([de_novo_assembly_trio.assembly_lowQ_beds, []])),
			"trio_zipped_assembly_fastas": flatten(select_first([de_novo_assembly_trio.zipped_assembly_fastas, []])),
			"trio_assembly_stats": flatten(select_first([de_novo_assembly_trio.assembly_stats, []])),
			"trio_hifiasm_logs": select_first([de_novo_assembly_trio.hifiasm_logs, []]),
			"trio_assembly_qc": select_first([de_novo_assembly_trio.assembly_qc, []]),
			"trio_merqury_qvs": select_first([de_novo_assembly_trio.merqury_qvs, []]),
			"trio_merqury_logs": select_first([de_novo_assembly_trio.merqury_logs, []]),
			"trio_merged_asm_bams": flatten(trio_merged_bam_files),
			"trio_paftools_vcf": flatten(trio_paftools_vcf_files),
			"trio_paftools_vcf_stats": flatten(select_first([de_novo_assembly_trio.paftools_vcf_stats, []]))
		} # !StringCoercion

		call OrganizeOutputs.create_timestamp {
			input:
				runtime_attributes = backend_configuration.on_demand_runtime_attributes
		}

		call OrganizeOutputs.organize_outputs {
			input:
				identifier = cohort.cohort_id,
				workflow_outputs_pre_upload = workflow_outputs_pre_upload,
				timestamp = create_timestamp.timestamp,
				workflow_name = workflow_name,
				workflow_version = workflow_version,
				output_bucket = select_first([output_bucket]),
				backend = backend,
				runtime_attributes = backend_configuration.on_demand_runtime_attributes
		}
	}

	output {
		# de_novo_assembly_sample output
		Array[Array[File]?] assembly_noseq_gfas = de_novo_assembly_sample.assembly_noseq_gfas
		Array[Array[File]?] assembly_lowQ_beds = de_novo_assembly_sample.assembly_lowQ_beds
		Array[Array[File]?] zipped_assembly_fastas = de_novo_assembly_sample.zipped_assembly_fastas
		Array[Array[File]?] assembly_stats = de_novo_assembly_sample.assembly_stats
		Array[File?] hifiasm_logs = de_novo_assembly_sample.hifiasm_log
		Array[File?] assembly_qc = de_novo_assembly_sample.assembly_qc
		Array[File?] merqury_qvs = de_novo_assembly_sample.merqury_qv
		Array[File?] merqury_logs = de_novo_assembly_sample.merqury_log

		Array[Array[IndexData]?] merged_bams = de_novo_assembly_sample.merged_bams
		Array[Array[IndexData]?] paftools_vcf = de_novo_assembly_sample.paftools_vcfs
		Array[Array[File]?] paftools_vcf_stats = de_novo_assembly_sample.paftools_vcf_stats

		# de_novo_assembly_trio output
		Array[Map[String, String]]? haplotype_key = de_novo_assembly_trio.haplotype_key
		Array[Array[File]]? trio_assembly_noseq_gfas = de_novo_assembly_trio.assembly_noseq_gfas
		Array[Array[File]]? trio_assembly_lowQ_beds = de_novo_assembly_trio.assembly_lowQ_beds
		Array[Array[File]]? trio_zipped_assembly_fastas = de_novo_assembly_trio.zipped_assembly_fastas
		Array[Array[File]]? trio_assembly_stats = de_novo_assembly_trio.assembly_stats
		Array[File]? trio_hifiasm_logs = de_novo_assembly_trio.hifiasm_logs
		Array[File]? trio_assembly_qc = de_novo_assembly_trio.assembly_qc
		Array[File]? trio_merqury_qvs = de_novo_assembly_trio.merqury_qvs
		Array[File]? trio_merqury_logs = de_novo_assembly_trio.merqury_logs
		Array[Array[IndexData]]? trio_merged_asm_bams = de_novo_assembly_trio.merged_bams

		Array[Array[IndexData]]? trio_paftools_vcf = de_novo_assembly_trio.paftools_vcfs
		Array[Array[File]]? trio_paftools_vcf_stats = de_novo_assembly_trio.paftools_vcf_stats

		# Manifest of files copied to output_bucket
		File? output_manifest_json = organize_outputs.output_manifest_json
		File? output_manifest_tsv = organize_outputs.output_manifest_tsv


	}

	parameter_meta {
		cohort: {help: "Sample information for the cohort"}
		references: {help: "Array of Reference genome data"}
		trio_low_depth_override: {help: "Force the trio depth mode: true = low-depth (yak -b0, hifiasm -c1 -d1), false = standard (yak -b37, hifiasm -c2 -d5). Unset = decide from parental BAM size (<41 GB = low-depth), which assumes whole-genome BAMs"}
		backend: {help: "Backend where the workflow will be executed ['GCP', 'Azure', 'AWS', 'HPC']"}
		zones: {help: "Zones where compute will take place; required if backend is set to 'AWS' or 'GCP'"}
		aws_spot_queue_arn: {help: "Queue ARN for the spot batch queue; required if backend is set to 'AWS'"}
		aws_on_demand_queue_arn: {help: "Queue ARN for the on demand batch queue; required if backend is set to 'AWS'"}
		container_registry: {help: "Container registry where workflow images are hosted, e.g. northamerica-northeast2-docker.pkg.dev/workflow-resources/workflow-images. Every task image is taken from it by digest. If left blank, PacBio's public Quay.io registry is used, which lacks the fast_hifiasm, yak_samtools and sv-merge-tools images."}
		preemptible: {help: "Where possible, run tasks preemptibly"}
		output_bucket: {help: "[OPTIONAL] Bucket to copy workflow outputs to, under <output_bucket>/<workflow_name>/<workflow_version>/<timestamp>/<cohort_id>/<output_name>/. If not specified, outputs remain in the default execution path."}
	}
}
