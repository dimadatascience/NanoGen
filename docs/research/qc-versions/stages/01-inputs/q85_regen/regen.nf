// Ticket 85 driver: regenerate a sample's tagged BAM from FASTQ with prototype aa30310's
// own modules (BLAZE --known-bc-list -> MERGE_READS -> MINIMAP2 -> FIXTAGS), then
// coordinate-sort and index it. Stops before SPLIT_BAM: the per-cell tail runs later
// from the tagged BAM. Lives in a copy of the prototype tree so ${baseDir}/bin resolves.
nextflow.enable.dsl = 2

include { BLAZE } from "./subworkflows/long_reads/modules/blaze.nf"
include { MERGE_READS } from "./subworkflows/long_reads/modules/merge_reads.nf"
include { MINIMAP2 } from "./subworkflows/long_reads/modules/minimap2.nf"
include { FIXTAGS } from "./subworkflows/long_reads/modules/fix_bam_tags.nf"

process SORT_INDEX {
  tag "${sample_name}"
  publishDir "${params.outdir}/bams", mode: 'move'

  input:
  tuple val(sample_name), path(bam)

  output:
  tuple val(sample_name), path("${sample_name}_knownbc_CB_UB.bam"), path("${sample_name}_knownbc_CB_UB.bam.bai")

  script:
  """
  samtools sort -@ ${task.cpus} -m 1G -o ${sample_name}_knownbc_CB_UB.bam ${bam}
  samtools index -@ ${task.cpus} ${sample_name}_knownbc_CB_UB.bam
  """
}

workflow {
  // Same parsing as main.nf extract_csv: [sample, lane, fastq, known_bc], one row per lane
  def rows = file(params.input).splitCsv(header: true)
  ch = Channel.fromList(rows.collect { r ->
    [r.sample, r.lane, r.fastq, r.known_bc ? file(r.known_bc, checkIfExists: true) : []]
  })
  BLAZE(ch)
  MERGE_READS(BLAZE.out.filtered_fastq.groupTuple(by: 0))
  MINIMAP2(MERGE_READS.out.filtered_fastq)
  FIXTAGS(MINIMAP2.out.bam)
  SORT_INDEX(FIXTAGS.out.bam)
}
