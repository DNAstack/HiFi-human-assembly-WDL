version 1.0

# Performs de novo assembly on a trio, using parental information and phasing to improve the assembly.
# This workflow will run if `Cohort.run_de_novo_assembly_trio` is set to `true`. The cohort must include at least one valid trio (child, father, and mother).

import "../assembly_structs.wdl"
import "../tasks/samtools_fasta.wdl" as SamtoolsFasta
import "../assemble_genome/assemble_genome.wdl" as AssembleGenome
import "../wdl-common/wdl/tasks/zip_index_vcf.wdl" as ZipIndexVcf
import "../tasks/bcftools_stats.wdl" as BcftoolsStats

workflow de_novo_assembly_trio {
	input {
		Cohort cohort

		Array[ReferenceData] references

		Int? yak_override_mem_gb
		Boolean? trio_low_depth_override

		String backend
		RuntimeAttributes default_runtime_attributes
		RuntimeAttributes on_demand_runtime_attributes
	}

	call parse_families {
		input:
			cohort_json = write_json(cohort),
			runtime_attributes = default_runtime_attributes
	}

	Array[FamilySampleIndices] families = read_json(parse_families.families_json)


	# Run de_novo_assembly for each child with mother and father samples present in the cohort
	# Multiple children per family and multiple unrelated families can be included in the cohort and will each produce separate child assemblies
	scatter (family in families) {
		Sample father = cohort.samples[family.father_index]
		Sample mother = cohort.samples[family.mother_index]

		# Parental reads are streamed from the BAMs straight into yak (no intermediate FASTA)

		# if parental coverage is low, keep singleton kmers from parents and use them to bin child reads
		# if parental coverage is high, use bloom filter and require that a kmer occur >= 5 times in
		#     one parent and <2 times in the other parent to be used for binning
		# The original cutoff was 90 GB of uncompressed parental FASTA. For HiFi BAMs without kinetics tags the
		#     FASTA is ~2.2x the BAM size, so the equivalent cutoff is ~41 GB of BAM. BAMs that carry kinetics
		#     (or other large tags) are much bigger per base, so this overestimates their depth; set
		#     yak_override_mem_gb if needed.
		# Observed peak memory for 24 threads: 65.6 GB without bloom filter (~43 GB BAMs); 50 GB was not enough
		#     with the bloom filter for ~48 GB BAMs, so both default to 96 GB.
		# The size rule assumes whole-genome BAMs. For reads restricted to part of the genome (test subsets) it
		#     picks low-depth mode whatever the coverage, so trio_low_depth_override sets the mode explicitly.
		Boolean low_depth_from_size = if ((size(father.movie_bams, "GB") < 41) && (size(mother.movie_bams, "GB") < 41)) then true else false
		Boolean low_depth = select_first([trio_low_depth_override, low_depth_from_size])

		Boolean yak_use_bloom_filter = !low_depth
		String yak_params = if (low_depth) then "-b0" else "-b37"
		Int yak_mem_gb = 96
		String hifiasm_extra_params = if (low_depth) then "-c1 -d1" else "-c2 -d5"

		call yak_count as yak_count_father {
			input:
				sample_id = father.sample_id,
				bams = father.movie_bams,
				yak_params = yak_params,
				two_pass = yak_use_bloom_filter,
				mem_gb = select_first([yak_override_mem_gb, yak_mem_gb]),
				runtime_attributes = default_runtime_attributes
		}

		call yak_count as yak_count_mother {
			input:
				sample_id = mother.sample_id,
				bams = mother.movie_bams,
				yak_params = yak_params,
				two_pass = yak_use_bloom_filter,
				mem_gb = select_first([yak_override_mem_gb, yak_mem_gb]),
				runtime_attributes = default_runtime_attributes
		}

		# Father is haplotype 1; mother is haplotype 2
		Map[String, String] haplotype_key_map = {
			"hap1": father.sample_id,
			"hap2": mother.sample_id
		}

		scatter (child_index in family.child_indices) {
			Sample child = cohort.samples[child_index]

			scatter (movie_bam in child.movie_bams) {
				call SamtoolsFasta.samtools_fasta as samtools_fasta_child {
					input:
						bam = movie_bam,
						runtime_attributes = default_runtime_attributes
				}
			}

			call AssembleGenome.assemble_genome {
				input:
					sample_id = "~{cohort.cohort_id}.~{child.sample_id}",
					reads_fastas = samtools_fasta_child.reads_fasta,
					references = references,
					hifiasm_extra_params = hifiasm_extra_params,
					father_yak = yak_count_father.yak,
					mother_yak = yak_count_mother.yak,
					backend = backend,
					default_runtime_attributes = default_runtime_attributes,
					on_demand_runtime_attributes = on_demand_runtime_attributes
			}

			scatter (aln in assemble_genome.alignments) {
				ReferenceData ref = aln.left
				IndexData bam = aln.right

				call AssembleGenome.paftools {
					input:
						bam = bam.data,
						sample = child.sample_id,
						bam_index = bam.data_index,
						reference = ref.fasta.data,
						runtime_attributes = default_runtime_attributes
				}


				call ZipIndexVcf.zip_index_vcf {
					input:
						vcf = paftools.paftools_vcf,
						runtime_attributes = default_runtime_attributes
				}

				IndexData paftools_vcf = {
					"data": zip_index_vcf.zipped_vcf,
					"data_index": zip_index_vcf.zipped_vcf_index
				}

				call BcftoolsStats.bcftools_stats {
					input:
						vcf = zip_index_vcf.zipped_vcf,
						params = "--samples ~{child.sample_id}",
						reference = ref.fasta.data,
						runtime_attributes = default_runtime_attributes
				}

			}

		}
	}

	output {
		Array[Map[String, String]] haplotype_key = haplotype_key_map
		Array[Array[File]] assembly_noseq_gfas = flatten(assemble_genome.assembly_noseq_gfas)
		Array[Array[File]] assembly_lowQ_beds = flatten(assemble_genome.assembly_lowQ_beds)
		Array[Array[File]] zipped_assembly_fastas = flatten(assemble_genome.zipped_assembly_fastas)
		Array[Array[File]] assembly_stats = flatten(assemble_genome.assembly_stats)
		Array[File] hifiasm_logs = flatten(assemble_genome.hifiasm_log)
		Array[File] assembly_qc = flatten(assemble_genome.assembly_qc_tsv)
		Array[File] merqury_qvs = flatten(assemble_genome.merqury_qv_table)
		Array[File] merqury_logs = flatten(assemble_genome.merqury_log)

		Array[Array[IndexData]] merged_bams = flatten(assemble_genome.merged_bams)
		Array[Array[IndexData]] paftools_vcfs = flatten(paftools_vcf)
		Array[Array[File]] paftools_vcf_stats = flatten(bcftools_stats.stats)

	}

	parameter_meta {
		cohort: {help: "Sample information for the cohort"}
		references: {help: "Array of Reference genomes data"}
		default_runtime_attributes: {help: "Default RuntimeAttributes; spot if preemptible was set to true, otherwise on_demand"}
		on_demand_runtime_attributes: {help: "RuntimeAttributes for tasks that require dedicated instances"}
	}
}

task parse_families {
	input {
		File cohort_json

		RuntimeAttributes runtime_attributes
	}

	command <<<
		set -euo pipefail

		parse_cohort.py --version

		parse_cohort.py \
			--cohort_json ~{cohort_json} \
			--parse_families
	>>>

	output {
		File families_json = "families.json"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/pyyaml@sha256:f51db733249c29aec06fad2ab02695379aeebabb81fe30f36209d737dd381be1"
		cpu: 2
		memory: "4 GB"
		disk: "20 GB"
		disks: "local-disk " + "20" + " HDD"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}

task yak_count {
	input {
		String sample_id
		Array[File] bams

		String yak_params
		# yak reads its input twice when the bloom filter is on (-b > 0), so a second, identical stream is needed
		Boolean two_pass
		Int mem_gb

		RuntimeAttributes runtime_attributes
	}

	Int threads = 24
	Int samtools_threads = 8
	# BAMs + yak output; SSD throughput scales with size, so keep a 500 GB floor
	Int min_disk_size = 500
	Int computed_disk_size = ceil(size(bams, "GB") * 1.5 + 80)
	Int disk_size = if (computed_disk_size > min_disk_size) then computed_disk_size else min_disk_size

	command <<<
		set -euo pipefail

		echo "yak version: $(yak version)"
		samtools --version | head -1

		# Catch truncated BAMs up front (missing EOF block); -u allows unaligned BAMs
		samtools quickcheck -u -v ~{sep=' ' bams}

		# Write every BAM as FASTA to stdout, in order; record samtools' exit status so a
		# failure inside the process substitution can't silently truncate yak's input.
		# samtools 1.14 can exit 0 on a read error when run with -@ > 0, so its log is checked as well.
		stream_fasta() {
			local status=0
			for bam in ~{sep=' ' bams}; do
				samtools fasta -@ ~{samtools_threads} "$bam" 2>> samtools_fasta.log || { status=$?; break; }
			done
			echo "$status" >> samtools_fasta.status
		}

		n_streams=~{if two_pass then 2 else 1}

		if [[ $n_streams -eq 2 ]]; then
			yak count \
				-t ~{threads} \
				-o ~{sample_id}.yak \
				~{yak_params} \
				<(stream_fasta) \
				<(stream_fasta)
		else
			yak count \
				-t ~{threads} \
				-o ~{sample_id}.yak \
				~{yak_params} \
				<(stream_fasta)
		fi

		# Wait for the stream(s) to report their exit status, then require success
		for _ in $(seq 1 120); do
			[[ -f samtools_fasta.status && $(wc -l < samtools_fasta.status) -ge $n_streams ]] && break
			sleep 1
		done
		cat samtools_fasta.log >&2 || true
		if [[ ! -f samtools_fasta.status || $(wc -l < samtools_fasta.status) -lt $n_streams ]] \
			|| grep -qv '^0$' samtools_fasta.status \
			|| grep -qE '^\[E::|Failed to read|truncated' samtools_fasta.log; then
			echo "samtools fasta did not complete successfully for every input stream" >&2
			exit 1
		fi
	>>>

	output {
		File yak = "~{sample_id}.yak"
	}

	runtime {
		docker: "~{runtime_attributes.container_registry}/yak_samtools@sha256:803459e84764808d9a5d784c9a3e8d6cc6e86a4f8f8a04c2845955f2a91f5747"
		cpu: threads
		memory: mem_gb + " GB"
		disk: disk_size + " GB"
		disks: "local-disk " + disk_size + " SSD"
		# N2 (Ice Lake) rather than the default N1
		cpuPlatform: "Intel Ice Lake"
		preemptible: runtime_attributes.preemptible_tries
		maxRetries: runtime_attributes.max_retries
		awsBatchRetryAttempts: runtime_attributes.max_retries
		queueArn: runtime_attributes.queue_arn
		zones: runtime_attributes.zones
	}
}
