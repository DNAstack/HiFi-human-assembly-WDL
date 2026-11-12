version 1.0

# Copy workflow outputs to an output bucket.
# Adapted from the organize_outputs task in DNAstack's variant-triage-pipeline
# (workflows/tasks/organize_outputs.wdl); upload_outputs.sh is provided by the hifi_solves_tools image.

import "../wdl-common/wdl/structs.wdl"

task create_timestamp {
	input {
		RuntimeAttributes runtime_attributes
	}

	String tools_docker_image = (if (runtime_attributes.container_registry == "quay.io/pacbio") then "dnastack/" else runtime_attributes.container_registry + "/") + "hifi_solves_tools:2.1.2"

	command <<<
		set -euo pipefail

		date +%s > timestamp.txt
	>>>

	output {
		String timestamp = read_string("timestamp.txt")
	}

	runtime {
		docker: tools_docker_image
		cpu: 2
		memory: "4 GB"
		disk: "15 GB"
		disks: "local-disk 15 SSD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task organize_outputs {
	input {
		String identifier

		Map[String, Array[String]] workflow_outputs_pre_upload

		String timestamp

		String workflow_name
		String workflow_version

		String output_bucket
		String backend

		RuntimeAttributes runtime_attributes
	}

	Int disk_size = 20

	String workflow_version_semver = sub(workflow_version, "-.*$", "")
	String tools_docker_image = (if (runtime_attributes.container_registry == "quay.io/pacbio") then "dnastack/" else runtime_attributes.container_registry + "/") + "hifi_solves_tools:2.1.2"

	# upload_outputs.sh names the AWS backend "AWS-HealthOmics"; this workflow names it "AWS"
	String upload_backend = if (backend == "AWS") then "AWS-HealthOmics" else backend

	command <<<
		set -euo pipefail

		< ~{write_json(workflow_outputs_pre_upload)} \
			jq 'if type == "array" then map({(.left): .right}) | add else . end' \
			> "~{identifier}.outputs.json"

		upload_outputs.sh \
			-b "~{upload_backend}" \
			-i "~{identifier}" \
			-t "~{timestamp}" \
			-w "~{workflow_name}" \
			-v "~{workflow_version_semver}" \
			-o "~{sub(output_bucket, "/+$", "")}" \
			-j "~{identifier}.outputs.json" \
			-p "~{identifier}.outputs"
	>>>

	output {
		File output_manifest_json = "~{identifier}.outputs.manifest.json"
		File output_manifest_tsv = "~{identifier}.outputs.manifest.tsv"
	}

	runtime {
		docker: tools_docker_image
		cpu: 2
		memory: "4 GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}
