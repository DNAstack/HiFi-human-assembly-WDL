version 1.0

# Convert a BAM to a bgzip-compressed FASTA file using samtools
#
# Local copy of wdl-common/wdl/tasks/samtools_fasta.wdl (the submodule is shared with other workflows).
# Differences from the original:
#   - writes BGZF-compressed FASTA (<bam_basename>.fasta.gz, ~3x smaller); hifiasm and yak read it directly
#   - local NVMe SSD instead of HDD: on HDD, localizing the BAM and writing the FASTA dominated the runtime.
#     Allocated in 375 GB drives (striped as RAID 0 when more than one); runs on N1, which allows any drive count

import "../wdl-common/wdl/structs.wdl"

task samtools_fasta {
	input {
		File bam

		RuntimeAttributes runtime_attributes
	}

	String bam_basename = basename(bam, ".bam")
	Int threads = 8
	# BAM + compressed FASTA (~0.75x BAM size for HiFi BAMs without kinetics)
	Int disk_size = ceil(size(bam, "GB") * 2 + 20)

	command <<<
		set -euo pipefail

		samtools --version

		# Catch a truncated BAM up front (missing EOF block); -u allows unaligned BAMs
		samtools quickcheck -u -v ~{bam}

		# Output is BGZF-compressed because the file name ends in .gz; -@ threads are used for compression
		samtools fasta \
			-@ ~{threads - 1} \
			-0 ~{bam_basename}.fasta.gz \
			~{bam} \
			2> samtools_fasta.log \
		|| { cat samtools_fasta.log >&2; exit 1; }
		cat samtools_fasta.log >&2

		# samtools 1.14 can exit 0 on a read error when run with -@ > 0
		if grep -qE '^\[E::|Failed to read|truncated' samtools_fasta.log; then
			echo "samtools fasta reported a read error" >&2
			exit 1
		fi
	>>>

	output {
		File reads_fasta = "~{bam_basename}.fasta.gz"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/samtools@sha256:cbe496e16773d4ad6f2eec4bd1b76ff142795d160f9dd418318f7162dcdaa685"
		cpu: threads
		memory: "8 GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " LOCAL"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}
