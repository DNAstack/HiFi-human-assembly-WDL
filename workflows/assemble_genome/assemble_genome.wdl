version 1.0

# Assemble a genome using hifiasm. Can be used for single-sample or trio-based assembly.

import "../assembly_structs.wdl"

workflow assemble_genome {
	input {
		String sample_id
		Array[File] reads_fastas

		Array[ReferenceData] references

		String? hifiasm_extra_params
		File? father_yak
		File? mother_yak

		String backend
		RuntimeAttributes default_runtime_attributes
		RuntimeAttributes on_demand_runtime_attributes
	}

	# Preemptible jobs in GCP cannot live >24h; force on-demand for assembly in GCP
	RuntimeAttributes assemble_runtime_attributes = if (backend == "GCP") then on_demand_runtime_attributes else default_runtime_attributes

	call hifiasm_assemble {
		input:
			sample_id = sample_id,
			reads_fastas = reads_fastas,
			extra_params = hifiasm_extra_params,
			father_yak = father_yak,
			mother_yak = mother_yak,
			runtime_attributes = assemble_runtime_attributes
	}

	scatter (gfa in hifiasm_assemble.assembly_hap_gfas) {
		# Convert gfa to zipped fasta; calculate assembly stats
		call gfa2fa {
			input:
				gfa = gfa,
				runtime_attributes = default_runtime_attributes 
		}
	}


	# Assembly QC: Merqury QV against the sample's own read k-mers; for trio assemblies, yak trioeval against the parents
	call meryl_count_reads {
		input:
			sample_id = sample_id,
			reads_fastas = reads_fastas,
			runtime_attributes = default_runtime_attributes
	}

	call merqury_qv {
		input:
			sample_id = sample_id,
			reads_meryl = meryl_count_reads.meryl_db,
			hap_fastas = gfa2fa.zipped_fasta,
			runtime_attributes = default_runtime_attributes
	}

	call assembly_qc {
		input:
			sample_id = sample_id,
			hap_fastas = gfa2fa.zipped_fasta,
			hifiasm_log = hifiasm_assemble.hifiasm_log,
			merqury_qv_txt = merqury_qv.qv,
			father_yak = father_yak,
			mother_yak = mother_yak,
			runtime_attributes = default_runtime_attributes
	}

	scatter (ref in references) {
		scatter (hap in gfa2fa.zipped_fasta) {
			call align_hifiasm {
				input:
					sample_id = sample_id,
					query_sequences = hap,
					reference = ref.fasta.data,
					reference_name = ref.name,
					runtime_attributes = default_runtime_attributes
			}

			IndexData sample_aligned_bam = {
				"data": align_hifiasm.asm_bam,
				"data_index": align_hifiasm.asm_bam_index
			}

			Pair[ReferenceData,IndexData] align_data = (ref, sample_aligned_bam)
		}

		Array[File] bamlist = align_hifiasm.asm_bam

		call merge_haps {
			input:
				sample_id = sample_id,
				bams = bamlist,
				refname = ref.name,
				runtime_attributes = default_runtime_attributes
		}


	}
	output {
		Array[File] assembly_noseq_gfas = hifiasm_assemble.assembly_noseq_gfas
		Array[File] assembly_lowQ_beds = hifiasm_assemble.assembly_lowQ_beds
		Array[File] zipped_assembly_fastas = gfa2fa.zipped_fasta
		Array[File] assembly_stats = gfa2fa.assembly_stats
		File hifiasm_log = hifiasm_assemble.hifiasm_log
		File assembly_qc_tsv = assembly_qc.qc_tsv
		File merqury_completeness = merqury_qv.completeness
		Array[IndexData] asm_bams = flatten(sample_aligned_bam)
		Array[IndexData] merged_bams = merge_haps.merged_bam
		Array[Pair[ReferenceData,IndexData]] alignments = flatten(align_data)
	}

	parameter_meta {
		sample_id: {help: "Sample ID; used for naming files"}
		reads_fastas: {help: "Reads in fasta format to be used for assembly; one for each movie bam to be used in assembly. Reads fastas from one or more sample may be combined to use in the assembly"}
		references: {help: "Array of Reference genomes data"}
		hiiasm_extra_params: {help: "[OPTIONAL] Additional parameters to pass to hifiasm assembly"}
		father_yak: {help: "[OPTIONAL] kmer counts for the father; required if running trio-based assembly"}
		mother_yak: {help: "[OPTIONAL] kmer counts for the mother; required if running trio-based assembly"}
		default_runtime_attributes: {help: "Default RuntimeAttributes; spot if preemptible was set to true, otherwise on_demand"}
		on_demand_runtime_attributes: {help: "RuntimeAttributes for tasks that require dedicated instances"}
	}
}

# Note that this task will run ~25% faster on intel vs. AMD processors
task hifiasm_assemble {
	input {
		String sample_id
		Array[File] reads_fastas

		String? extra_params
		File? father_yak
		File? mother_yak

		RuntimeAttributes runtime_attributes
	}

	String prefix = "~{sample_id}.asm"
	Int threads = 48
	Int mem_gb = threads * 6
	# Sized from uncompressed FASTA (x4); gzipped FASTA is ~3x smaller, so scale it up accordingly
	Boolean reads_gzipped = sub("~{reads_fastas[0]}", "\\.gz$", "") != "~{reads_fastas[0]}"
	Float uncompressed_reads_gb = size(reads_fastas, "GB") * (if (reads_gzipped) then 3.5 else 1.0)
	# SSD throughput scales with size, so keep a 500 GB floor
	Int min_disk_size = 500
	Int computed_disk_size = ceil(uncompressed_reads_gb * 4 + 20)
	Int disk_size = if (computed_disk_size > min_disk_size) then computed_disk_size else min_disk_size

	command <<<
		set -euo pipefail

		echo "hifiasm version: $(hifiasm --version)"

		# hifiasm's log is kept as an output: the QC step reads the k-mer coverage peak and ERROR lines from it
		hifiasm \
			-o ~{prefix} \
			-t ~{threads} \
			~{extra_params} \
			~{"-1 " + father_yak} \
			~{"-2 " + mother_yak} \
			~{sep=' ' reads_fastas} \
			2> ~{prefix}.hifiasm.log \
		|| { status=$?; tail -n 200 ~{prefix}.hifiasm.log >&2; exit $status; }
		tail -n 200 ~{prefix}.hifiasm.log >&2
	>>>

	output {
		Array[File] assembly_hap_gfas = glob("~{prefix}.*.hap[12].p_ctg.gfa")
		Array[File] assembly_noseq_gfas = flatten([
			glob("~{prefix}.*.hap[12].p_ctg.noseq.gfa"),
			glob("~{prefix}.dip.[pr]_utg.noseq.gfa")
		])
		Array[File] assembly_lowQ_beds = flatten([
			glob("~{prefix}.*.hap[12].p_ctg.lowQ.bed"),
			glob("~{prefix}.dip.[pr]_utg.lowQ.bed")
		])
		File hifiasm_log = "~{prefix}.hifiasm.log"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/fast_hifiasm@sha256:3cbdd7659b60fd64e5ac10be42b98dd0b99ad14cdf830ea42a64ff9f90f652c7"  # docker/fast_hifiasm/Dockerfile
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		# N2 (Ice Lake) rather than the default N1: hifiasm is CPU-bound and faster on newer Intel cores
		cpuPlatform: "Intel Ice Lake"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task gfa2fa {
	input {
		File gfa

		RuntimeAttributes runtime_attributes
	}

	String gfa_basename = basename(gfa, ".gfa")
	Int disk_size = ceil(size(gfa, "GB") * 3 + 20)
	Int threads = 2

	command <<<
		set -euo pipefail

		echo "gfatools version: $(gfatools version)"

		bgzip --version

		gfatools gfa2fa \
			~{gfa} \
		| bgzip \
			--threads ~{threads} \
			--stdout \
		> ~{gfa_basename}.fasta.gz

		echo "calN50.js version: $(k8 /opt/calN50/calN50.js -v)"

		# Calculate assembly stats
		k8 \
			/opt/calN50/calN50.js \
			-L3.1g \
			~{gfa_basename}.fasta.gz \
		> ~{gfa_basename}.fasta.stats.txt
	>>>



	output {
		File zipped_fasta = "~{gfa_basename}.fasta.gz"
		File assembly_stats = "~{gfa_basename}.fasta.stats.txt"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/gfatools@sha256:5b68ed45a3dfce62936db039d2fe775866a5de9ed9e2e590d6af38c2ebcffd92"
		cpu: threads
		memory: "4 GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " LOCAL"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task align_hifiasm {
	input {
		String sample_id
		File query_sequences

		File reference
		String reference_name

		RuntimeAttributes runtime_attributes
	}

	Int threads = 16
	Int mem_gb = threads * 8
	# Local NVMe SSD on N2: an N2 VM with 12-20 vCPUs must have 2, 4, 8, 16 or 24 local SSDs (375 GB each),
	# so request at least 2 (750 GB); they are striped into one RAID 0 volume
	Int min_disk_size = 750
	Int computed_disk_size = ceil((size(query_sequences, "GB") + size(reference, "GB")) * 2 + 20)
	Int disk_size = if (computed_disk_size > min_disk_size) then computed_disk_size else min_disk_size

	command <<<
		set -euo pipefail

		echo "minimap2 version: $(minimap2 --version)"
		haplotype=$(basename ~{query_sequences} | sed -n 's/.*\(hap.\).*/\1/p')
		echo "$haplotype" > hap.txt

		samtools --version

		minimap2 \
			-t ~{threads - 4} \
			-L \
			--secondary=no \
			--eqx \
			--cs \
			-a \
			-x asm5 \
			-R "@RG\\tID:~{sample_id}_hifiasm\\tSM:~{sample_id}" \
			~{reference} \
			~{query_sequences} \
		| samtools sort \
			-@ 3 \
			-T ./TMP \
			-m 8G \
			-O BAM \
			-o "~{sample_id}.$haplotype.asm.~{reference_name}.bam"

		samtools index "~{sample_id}.$haplotype.asm.~{reference_name}.bam"
	>>>

	output {
		File asm_bam = glob("*.bam")[0]
		File asm_bam_index = glob("*.bam.bai")[0]
	}

	runtime {
		# minimap2 2.31 and samtools 1.21; the same pinned image the SV-calling workflows use
		docker: "~{runtime_attributes.container_registry}/sv-merge-tools@sha256:25c6d36ed1cf847896a81cf3854886e8bd316e35f088ad4003ad38cb22ad33cc"  # sv-merge-tools:0.1.0
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " LOCAL"
		# N2 (Ice Lake): allows 8 GB/vCPU, so 16 vCPU / 128 GB is not padded to 20 vCPUs as on N1
		cpuPlatform: "Intel Ice Lake"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task merge_haps {
	input {
		Array[File] bams
		String sample_id
		String refname
		
		RuntimeAttributes runtime_attributes
	}

	Int threads = 3
	# input BAMs + merged BAM
	Int disk_size = ceil(size(bams, "GB") * 2.5 + 20)
	Int mem_gb = threads * 8
	
	command <<<
		set -euo pipefail

		samtools merge \
			-@3 \
			-o ~{sample_id}.asm.~{refname}.bam \
			~{sep=' ' bams} 

		samtools index ~{sample_id}.asm.~{refname}.bam


	>>>

	output {
		IndexData merged_bam = {"data": "~{sample_id}.asm.~{refname}.bam",
								"data_index": "~{sample_id}.asm.~{refname}.bam.bai"}
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/align_hifiasm@sha256:0e8ad680b0e89376eb94fa8daa1a0269a4abe695ba39523a5c56a59d5c0e3953"
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " LOCAL"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task paftools {
	input {
		File bam
		File bam_index

		File reference

		String sample

		RuntimeAttributes runtime_attributes
	}

	String bam_basename = basename(bam, ".bam")
	Int threads = 2
	Int disk_size = ceil((size(bam, "GB") + size(reference, "GB")) * 3 + 20)
	Int mem_gb = threads * 8

	command <<<
		set -euo pipefail

		k8 /opt/minimap2-2.17/misc/paftools.js version

		samtools view -h ~{bam} | \
		k8 /opt/minimap2-2.17/misc/paftools.js sam2paf - | \
		sort -k6,6 -k8,8n | \
		k8 /opt/minimap2-2.17/misc/paftools.js call \
			-L5000 \
			-f ~{reference} \
			-s ~{sample} \
			- \
			> ~{bam_basename}.paftools.vcf

	>>>

	output {
		File paftools_vcf = "~{bam_basename}.paftools.vcf"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/align_hifiasm@sha256:0e8ad680b0e89376eb94fa8daa1a0269a4abe695ba39523a5c56a59d5c0e3953"
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " LOCAL"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

# Count the k-mers (k=21, Merqury's choice for a human genome) of a sample's reads, for assembly QV
task meryl_count_reads {
	input {
		String sample_id
		Array[File] reads_fastas

		RuntimeAttributes runtime_attributes
	}

	Int threads = 32
	Int mem_gb = 64
	Int disk_size = ceil(size(reads_fastas, "GB") * 2 + 100)

	# QC must not fail the run: on failure the archive is left empty, and merqury_qv then reports no QV
	command <<<
		set -uo pipefail

		: > ~{sample_id}.meryl.tar
		# Failure test only: meryl fails before counting
		echo "forced meryl failure" >&2; exit 1
		meryl --version 2>&1 | head -n 1 || true

		if ! meryl count \
				k=21 \
				threads=~{threads} \
				memory=~{mem_gb - 8} \
				~{sep=' ' reads_fastas} \
				output ~{sample_id}.meryl \
			|| ! tar -cf ~{sample_id}.meryl.tar ~{sample_id}.meryl; then
			echo "meryl count failed; QV will not be computed" >&2
			: > ~{sample_id}.meryl.tar
		fi
	>>>

	output {
		File meryl_db = "~{sample_id}.meryl.tar"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/merqury@sha256:9be67fe75aca872430717524c9470ce0eb9c2b4ce299e0ddee6cadc28dc2e6a6"  # merqury:1.4.1--hdfd78af_1 (bioconda)
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
		# QC must not fail the run; a failed step shows up in the QC table instead
		continueOnReturnCode: true
	}
}

# Merqury consensus QV of each haplotype (and both together) from assembly k-mers missing from the reads
task merqury_qv {
	input {
		String sample_id
		File reads_meryl
		Array[File] hap_fastas

		RuntimeAttributes runtime_attributes
	}

	Int threads = 16
	Int mem_gb = 64
	# read k-mer database, its extraction, and Merqury's per-assembly databases
	Int disk_size = ceil(size(reads_meryl, "GB") * 5 + size(hap_fastas, "GB") * 4 + 50)

	# QC must not fail the run: on failure the QV table is left empty (assembly_qc records the QV as not computed)
	command <<<
		set -uo pipefail

		: > ~{sample_id}.merqury.qv
		: > ~{sample_id}.merqury.completeness.stats
		: > ~{sample_id}.merqury.log

		# The image sets MERQURY only in its entrypoint, which the backend replaces
		export MERQURY=/usr/local/share/merqury

		reads_meryl=$(basename ~{reads_meryl} .tar)
		mkdir merqury
		if [[ -s ~{reads_meryl} ]]; then
			tar -xf ~{reads_meryl} \
				&& (cd merqury && OMP_NUM_THREADS=~{threads} merqury.sh "../$reads_meryl" ~{sep=' ' hap_fastas} ~{sample_id} > merqury.log 2>&1)
		else
			echo "No read k-mer database (meryl count failed)" > merqury/merqury.log
		fi
		cat merqury/merqury.log merqury/logs/*.log >> ~{sample_id}.merqury.log 2> /dev/null

		# merqury.sh can exit 0 when a step fails, so look for the QV table itself
		if [[ -s merqury/~{sample_id}.qv ]]; then
			cp merqury/~{sample_id}.qv ~{sample_id}.merqury.qv
			cp merqury/~{sample_id}.completeness.stats ~{sample_id}.merqury.completeness.stats
		else
			echo "Merqury wrote no QV table; QV not computed. End of its logs:" >&2
			tail -n 50 ~{sample_id}.merqury.log >&2
		fi
		cat ~{sample_id}.merqury.qv
		exit 0
	>>>

	output {
		File qv = "~{sample_id}.merqury.qv"
		File completeness = "~{sample_id}.merqury.completeness.stats"
		File log = "~{sample_id}.merqury.log"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/merqury@sha256:9be67fe75aca872430717524c9470ce0eb9c2b4ce299e0ddee6cadc28dc2e6a6"  # merqury:1.4.1--hdfd78af_1 (bioconda)
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
		# QC must not fail the run; a failed step shows up in the QC table instead
		continueOnReturnCode: true
	}
}

# Per-haplotype assembly QC, one TSV row per haplotype:
#   contigs, total_length, n50     from the FASTA index
#   qv                             Merqury QV against the sample's read k-mers
#   switch_error, hamming_error    yak trioeval against the parental k-mers (trio assemblies only; NA otherwise)
#                                  A QC step that fails leaves its values as not_computed, with a warning; it does not fail the run.
#   read_kmer_peak                 hifiasm's homozygous k-mer coverage peak (about the read depth)
#   hifiasm_error_lines            lines of hifiasm's log that start with ERROR (e.g. ERROR-purge)
#   warnings                       the thresholds below that the haplotype misses. The size thresholds assume a
#                                  whole human genome, so they also fire on reads restricted to a few chromosomes.
task assembly_qc {
	input {
		String sample_id
		Array[File] hap_fastas
		File hifiasm_log
		File merqury_qv_txt

		File? father_yak
		File? mother_yak

		Int min_read_kmer_peak = 25
		Int max_contigs = 1000
		Float min_total_length_gb = 2.6
		Float max_total_length_gb = 3.3
		Float min_n50_mb = 10
		Float min_qv = 40
		Float max_switch_error = 0.01
		Float max_hamming_error = 0.02

		RuntimeAttributes runtime_attributes
	}

	Int threads = 16
	# yak trioeval loads both parental k-mer tables into memory
	Int mem_gb = ceil((size(father_yak, "GB") + size(mother_yak, "GB")) * 1.2 + 16)
	Int disk_size = ceil((size(father_yak, "GB") + size(mother_yak, "GB") + size(hap_fastas, "GB")) * 1.5 + 20)

	command <<<
		set -euo pipefail

		: > ~{sample_id}.assembly_qc.tsv
		echo "yak version: $(yak version)"
		# Failure test only: yak trioeval fails
		yak() { if [[ "$1" == trioeval ]]; then echo "forced trioeval failure" >&2; return 1; fi; command yak "$@"; }
		samtools --version | head -1
		cat ~{merqury_qv_txt}

		read_kmer_peak=$(sed -n 's/.*peak_hom: \([0-9]*\);.*/\1/p' ~{hifiasm_log} | tail -n 1)
		read_kmer_peak=${read_kmer_peak:-NA}
		hifiasm_error_lines=$(grep -cE '^\[?ERROR' ~{hifiasm_log} || true)

		printf "sample_id\thaplotype\tcontigs\ttotal_length\tn50\tqv\tswitch_error\thamming_error\tread_kmer_peak\thifiasm_error_lines\twarnings\n" \
			> ~{sample_id}.assembly_qc.tsv

		for fasta in ~{sep=' ' hap_fastas}; do
			hap=$(basename "$fasta" | sed -n 's/.*\.\(hap[12]\)\..*/\1/p')

			# Contig count, total length and N50 (of the assembly's own length)
			samtools faidx --fai-idx "$hap.fai" --gzi-idx "$hap.gzi" "$fasta"
			read -r contigs total_length n50 < <(
				cut -f 2 "$hap.fai" \
				| sort -k1,1nr \
				| awk '{ len[NR] = $1; total += $1 }
					END {
						if (NR == 0) { print 0, 0, 0; exit }
						for (i = 1; i <= NR; i++) { sum += len[i]; if (sum * 2 >= total) { print NR, total, len[i]; exit } }
					}'
			)

			# Merqury names each assembly after its FASTA (minus .fasta.gz); column 4 is the QV
			# (the table is empty when Merqury failed)
			qv=$(awk -F '\t' -v hap="$hap" 'index($1, "." hap ".") { print $4 }' ~{merqury_qv_txt})
			qv=${qv:-not_computed}

			switch_error=NA
			hamming_error=NA
			if [[ -n "~{father_yak}" && -n "~{mother_yak}" ]]; then
				switch_error=""
				hamming_error=""
				if yak trioeval -t ~{threads} ~{father_yak} ~{mother_yak} "$fasta" > "$hap.trioeval.txt"; then
					switch_error=$(awk -F '\t' '$1 == "W" { print $4 }' "$hap.trioeval.txt")
					hamming_error=$(awk -F '\t' '$1 == "H" { print $4 }' "$hap.trioeval.txt")
				else
					echo "yak trioeval failed for $hap; switch and hamming errors not computed" >&2
				fi
				switch_error=${switch_error:-not_computed}
				hamming_error=${hamming_error:-not_computed}
			fi

			warnings=$(awk \
				-v peak="$read_kmer_peak" -v errs="$hifiasm_error_lines" -v contigs="$contigs" \
				-v total="$total_length" -v n50="$n50" -v qv="$qv" -v sw="$switch_error" -v ham="$hamming_error" \
				'BEGIN {
					w = ""
					if (peak != "NA" && peak < ~{min_read_kmer_peak}) w = w ",read_kmer_peak<~{min_read_kmer_peak}"
					if (errs > 0) w = w ",hifiasm_error_lines>0"
					if (contigs > ~{max_contigs}) w = w ",contigs>~{max_contigs}"
					if (total < ~{min_total_length_gb} * 1e9) w = w ",total_length<~{min_total_length_gb}Gb"
					if (total > ~{max_total_length_gb} * 1e9) w = w ",total_length>~{max_total_length_gb}Gb"
					if (n50 < ~{min_n50_mb} * 1e6) w = w ",n50<~{min_n50_mb}Mb"
					if (qv == "not_computed") w = w ",qv_not_computed"
					else if (qv < ~{min_qv}) w = w ",qv<~{min_qv}"
					if (sw == "not_computed") w = w ",switch_error_not_computed"
					else if (sw != "NA" && sw > ~{max_switch_error}) w = w ",switch_error>~{max_switch_error}"
					if (ham == "not_computed") w = w ",hamming_error_not_computed"
					else if (ham != "NA" && ham > ~{max_hamming_error}) w = w ",hamming_error>~{max_hamming_error}"
					print (w == "" ? "none" : substr(w, 2))
				}')

			printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
				"~{sample_id}" "$hap" "$contigs" "$total_length" "$n50" "$qv" "$switch_error" "$hamming_error" \
				"$read_kmer_peak" "$hifiasm_error_lines" "$warnings" \
				>> ~{sample_id}.assembly_qc.tsv
		done

		cat ~{sample_id}.assembly_qc.tsv
	>>>

	output {
		File qc_tsv = "~{sample_id}.assembly_qc.tsv"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/yak_samtools@sha256:803459e84764808d9a5d784c9a3e8d6cc6e86a4f8f8a04c2845955f2a91f5747"
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
		# QC must not fail the run; a failed step shows up in the QC table instead
		continueOnReturnCode: true
	}
}
