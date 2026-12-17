# NanoGen genotyping

Per-cell genotyping of targeted mutations from SCM-seq: 10x single-cell RNA-seq with targeted enrichment, sequenced on Oxford Nanopore.

## Language

### Comparing callers

**Call**:
The genotype assigned to one cell × target: MUT, WT or NA.
_Avoid_: genotype (when the per-cell × target result is meant)

**Hard flip**:
A call that changes between MUT and WT when two pipeline versions are compared.
_Avoid_: discordance, regression

**Soft flip**:
A call that changes to or from NA when two pipeline versions are compared.
_Avoid_: dropout, gain

**Attribution ladder**:
An ordered sequence of pipeline states, each adding one change on top of the previous one. Each step between states is a **rung**, and each rung's flips are attributed to the change it adds.
_Avoid_: ablation (an ablation removes changes one at a time from the final state)

### Negative controls

**Negative-control cell**:
A cell of a type that cannot carry the tumour mutation (T, B or NK), used to measure how often a wild-type cell reads MUT.
_Avoid_: normal cell, background cell

**Tumour compartment**:
The cells annotated as leukaemic in a sample. Ambiguous cells belong neither to it nor to the negative-control cells.
_Avoid_: blasts (when the annotated group is meant)

**Clonal target**:
A target whose mutation is carried by essentially every cell of the tumour compartment, so a sensitive caller should call most covered tumour cells MUT.
_Avoid_: driver, truncal, trunk tier (a bulk WES estimate, not this property)

**Clonal set**:
The targets a confirmation scoring pre-registered as clonal targets before scoring, used to measure a caller's sensitivity. Membership records that selection, not a fresh judgement: a target can be clonal yet outside the set, for example when its sample entered the scoring as having no WES.
_Avoid_: clonal (when membership of the set is meant)

**Held-out split**:
A random split of a sample's negative-control cells into two halves: one half estimates the contamination rate, and the other half tests whether the caller's false MUT calls match what that rate predicts.

**Pass bar**:
The pre-registered criteria (calibration in negative-control cells, precision and sensitivity in the tumour compartment) a caller must meet on a sample. A target that lacks the data to test a criterion is *not evaluable* for it, which is distinct from failing it.

**Clone fraction**:
The fraction of covered cells in a compartment that carry a target's mutation, estimated per target from calls.
_Avoid_: VAF, allele frequency (those are per-molecule, not per-cell)

**Lymphoid-plausible target**:
A target whose mutation could truly be present in lymphoid cells, because it belongs to the clonal-haematopoiesis gene class or arose early in the clone. Negative-control cells cannot be assumed wild-type there.
_Avoid_: CH target (when the class assignment is meant)

**Myeloid-restricted target**:
Any target that is not lymphoid-plausible. Only at these targets does a MUT call in a negative-control cell count as a false MUT.

### Bulk WES identity

**Study ID**:
The identifier of a patient sample in the study: PALM-nn for paediatric samples (with a timepoint suffix such as -E or -R), or the WES folder label (AML2, sAML16, …) for adult samples.
_Avoid_: patient number (when a coded WES ID is meant)

**WES ID key**:
The authoritative table that maps each coded WES sequencing ID, tumour or normal, to its study ID. It is the only source for that mapping: a sample's name or folder label never establishes it on its own.
_Avoid_: lab sheet (which holds aliases and coverage, not the mapping)

**Batch prefix**:
The leading `PALM04` of a coded WES ID such as `PALM04xxxx-1TAD104`. It marks the sequencing batch, not the patient: `PALM04xxxx` is not PALM-04. Only the WES ID key turns the code that follows into a study ID.

### Bulk WES clonality

**WES tier**:
The class bulk WES assigns to a mutation from its copy-number-corrected cancer-cell fraction: **trunk** (point estimate ≥ 0.8), **subclonal** (below 0.8), or **untiered** (no WES call, or no corrected fraction can be computed, as in a non-diploid sample without mutation multiplicity). The single-cell clone fraction never moves a mutation between tiers.
_Avoid_: clonal, truncal (when the trunk tier is meant)

### UMI collapse

**Over-split**:
One molecule counted as two or more molecules, because its UMI copies were not grouped together.
_Avoid_: duplicate (ambiguous with PCR duplicates of one read)

**Over-merge**:
Two or more distinct molecules counted as one, because their UMIs were grouped together.
_Avoid_: collision (a collision is only the chance similarity that can cause it)

**Cross-cell null**:
The UMI similarity expected by chance, measured between UMIs at the same target in *different* cells, where no two UMIs can come from the same molecule.

**Short-read anchor**:
The independent molecule identity given by the 10x short-read UMIs of the same cell and gene, against which long-read molecule grouping is checked.

**QC flag**:
A pre-registered alarm on a quality-control metric that fired: a prompt to investigate, not a verdict and not a pass bar.
_Avoid_: failure

### Calling WT

**WT UMI threshold (k_min)**:
The minimum number of WT UMIs a cell × target needs before it can be called WT; below it the call is NA. Set per variant class. Distinct from the reads needed per UMI and from the mutant UMIs needed for MUT.
_Avoid_: WT depth threshold, depth, coverage

**Het miss**:
A heterozygous mutant cell whose observed UMIs all, or nearly all, come from the WT allele, so it looks WT. The tolerated probability of a het miss at the reference allele fraction is what k_min is chosen against.
_Avoid_: het dropout, allelic dropout
