# D2-CD33 transcripts, rs12459419, and 2–3 backup splicing events for pediatric AML

Research note for issue #168 (part of #167). Retrieved 2026-12-19. No patient data here.

**Bottom line.**
- **Exon 2 of CD33 is chr19:51,225,218–51,225,598 (GRCh38, + strand, 381 nt, in frame).** It encodes the IgV domain that gemtuzumab binds.
- **rs12459419 is chr19:51,225,221 C>T.** That is the 4th nucleotide of exon 2: c.41C>T, p.Ala14Val on NM_001772.4.
- **In GENCODE v32–v48 (which covers 10x refdata 2020-A/2024-A), CD33 has 2 full-length coding transcripts and 2 ΔE2 coding transcripts:**
  - Full-length (exon 2 included): **ENST00000262262.5** (MANE Select) and **ENST00000391796.7**.
  - ΔE2 (D2-CD33): **ENST00000421133.6** and **ENST00000436584.6**.
- **Ensembl 116 adds ten more CD33 transcripts.** A GTF from that release would split the ΔE2 signal across 8 transcripts.
- **Count reads at the exon 3 acceptor, not transcripts.** In the MANE transcript, the exon 3 acceptor sits ~1.0 kb from the annotated poly(A) site (~2.4 kb if the extended 3′ UTR is used). An exon2→exon3 read and an exon1→exon3 read need the same length to be counted, so this count is fair to both forms. Transcript-level quantification is not.
- **Ranked backup events:**
  1. WT1 ±KTS / ±exon 5
  2. MECOM (EVI1 vs MDS1-EVI1 / EVI1-Δ324)
  3. CD33's own terminal-exon choice (exon 7 vs "7a"), used as the easily measured internal control

  CD47, MCL1 and BCL2 events are too far from the 3′ end to measure.

---

## 1. CD33 gene and exon 2

Source: Ensembl REST `lookup/symbol/homo_sapiens/CD33?expand=1` (release 116, GRCh38) [E1]; UCSC API GENCODE tracks V32/V39/V44/V47/V48 [U1].

- **Gene:** ENSG00000105383.18, chr19:51,217,033–51,243,860, + strand.
- **Exon structure of the MANE Select / Ensembl canonical transcript ENST00000262262.5** (identical to RefSeq NM_001772.4: 1,462 nt, 1462M):

| exon | GRCh38 coordinates | length (nt) | mRNA position | nt from exon start to annotated 3′ end |
|---|---|---|---|---|
| 1 | 51,225,080–51,225,155 | 76 | 1–76 | 1,462 |
| *intron 1* | 51,225,156–51,225,217 | **62** | | |
| **2** | **51,225,218–51,225,598** | **381** | 77–457 | **1,386** |
| 3 | 51,225,803–51,226,081 | 279 | 458–736 | 1,005 |
| 4 | 51,226,309–51,226,356 | 48 | 737–784 | 726 |
| 5 | 51,235,157–51,235,253 | 97 | 785–881 | 678 |
| 6 | 51,235,595–51,235,676 | 82 | 882–963 | 581 |
| 7 | 51,239,518–51,240,016 | 499 | 964–1,462 | 499 |

- The CDS starts at 51,225,119 in exon 1, so exon 1 holds only 37 coding nt. Exon 2 is 381 nt = 127 codons, so skipping it keeps the frame. The D2 protein keeps the IgC domain but loses the IgV domain [L1, L4].
- **Intron 1 is only 62 nt.** Intron-1 retention, reported as a novel CD33 variant by Malik et al. [L3], shifts the read by just 62 nt.
- **Exon 1 is only 76–92 nt.** A ΔE2 read anchors on exon 1 with ≤92 nt at the exon1→exon3 junction. minimap2 can soft-clip such a short anchor.

## 2. rs12459419

| field | value | source |
|---|---|---|
| GRCh38 position | **chr19:51,225,221** (NC_000019.10:g.51225221C>T); other alleles A and G also exist | dbSNP API [D1], Ensembl [E2] |
| position in the exon | 4th nt of exon 2 (51,225,218 + 3) | derived from [E1] |
| HGVS (full-length) | NM_001772.4:c.41C>T, NP_001763.3:p.Ala14Val | [D1] |
| HGVS (D2 RefSeq) | NM_001082618.2:c.37+66C>T: "intronic", because exon 2 is skipped in that transcript | [D1] |
| consequence | missense; exonic splicing enhancer; the T allele increases exon-2 skipping | [D1], [L1] |

**How genotype relates to the D2 fraction:**
- **COG AAML0531 (pediatric, n = 816), Lamba et al. 2017 [L1]:**
  - Genotypes: CC 51%, CT 39%, TT 10%; minor allele frequency 30%.
  - The T allele went with more D2-CD33 transcript (P < 1e-6) and lower blast surface CD33 (P < 1e-6).
  - In CC patients, GO lowered relapse risk: 26% with GO vs 49% without (P < .001).
  - In CT/TT patients, GO made no difference: 39% vs 40% (P = .85).
- **Malik et al. 2015 [L3]:** each T allele lowers full-length CD33 by ~25%. Seen in AML leukocytes as well as brain.
- **Lamba et al. 2018 [L5]:** the SNP also sets CD33 levels in *normal regenerating monocytes* of AML patients.
  - This matters for the blasts-vs-normal design: genotype shifts both compartments. Compare blasts with normal myeloid cells **within a patient**, and stratify or adjust patients by genotype.
- **Counter-evidence in adults:**
  - No effect of the SNP on GO response in UK MRC/NCRI trials [L6].
  - No association with outcome for SGN-CD33A [L7].
  - The prognostic claim is pediatric (COG), not universal.
  - Lamba's group later combined six CD33 SNPs into a PGx score [L8].
- **Genotyping from our reads:** the SNP lies in the skipped exon, so **only exon-2-included reads carry the allele.**
  - A T/C het will show C-skewed allelic imbalance in full-length reads, so it reads as an allele ratio, not a genotype.
  - Reads must reach ≥1,383 nt from the poly(A) site.
  - Genotype from DNA (WES or germline) where it exists.

## 3. Which transcripts are full-length (FL) vs ΔE2

Exon 2 = 51,225,218–51,225,598. "Skips E4" = lacks exon 4 (51,226,309–51,226,356).

### 3a. GENCODE v32 → v48 (unchanged in v32, v39, v44, v47, v48) [U1]

This is the likely set if the run used 10x refdata 2020-A (v32) or 2024-A (v44), or any GENCODE ≤ v48.

| transcript | class | structure / note |
|---|---|---|
| **ENST00000262262.5** (CD33-201) | **FL**, MANE Select, TSL1 | 7 exons, 3′ end 51,240,016 |
| **ENST00000391796.7** (CD33-202) | **FL** | Includes exon 2. Its terminal exon is the alternative "7a" (51,235,823–51,235,966) instead of exon 7, giving a different C-terminus (CDS ends 51,235,831). |
| **ENST00000421133.6** (CD33-203) | **ΔE2** (D2-CD33 / CD33m) | exon1→exon3…exon7; 3′ end 51,239,942 |
| **ENST00000436584.6** (CD33-204) | **ΔE2** | ΔE2 with exon 6 read through into intron 6 (51,235,595–51,236,572); CDS ends 51,235,772 (alternative C-terminus) |
| ENST00000601785.5 (CD33-207) | retained intron, **contains exon 2** | first "exon" 51,225,131–51,225,598 = exon 1 + intron 1 + exon 2 (Malik's intron-1 retention [L3]); alternative 3′ ss in exon 6 (51,235,518). **Ambiguous:** E2+, non-coding. Don't pool it with FL. |
| ENST00000598473.1 (CD33-205) | retained intron | starts inside exon 3 (51,225,966): **uninformative** for exon 2 |
| ENST00000600557.1 (CD33-206) | 3′ fragment | 51,239,267–51,240,015: **uninformative** |

### 3b. Ensembl 116 (current; the GENCODE release matched to it was not checked) [E1, E3]

Changes from v48:
- ENST00000391796 → **.8**: same exons, start 51,225,064.
- ENST00000421133 → **.7**: 3′ exon extended to 51,241,438, i.e. a 1,422-nt longer 3′ UTR.

Added transcripts:

| transcript | biotype / tags | class | note |
|---|---|---|---|
| ENST00000921670.2 (211) | protein_coding, **gencode_primary** | FL, **skips E4** | ambiguous for FL vs ΔE2 tables: includes E2 |
| ENST00000945453.2 (212) | protein_coding | FL | two upstream 5′ exons (from 51,217,033) |
| ENST00001093399.1 (216) | protein_coding | FL | alternative 3′ ss in exon 6 (51,235,531) |
| ENST00001142014.1 (217) | protein_coding, ens_canon_extended | FL | MANE exons + extended 3′ UTR (to 51,241,438) |
| ENST00000850910.1 (208) | NMD | ΔE2 | + exon 7a-like (51,235,823–943) + exon 7 |
| ENST00000850911.1 (209) | NMD | ΔE2 | alternative 3′ ss in exon 6 (51,235,518) |
| ENST00000896216.2 (210) | protein_coding | ΔE2, skips E4 | |
| ENST00000986625.1 (213) | protein_coding | ΔE2 | terminal exon 7a-like (51,235,823–51,236,157) |
| ENST00001093397.1 (214) | protein_coding | ΔE2, skips E5 + E6 | exon1-3-4-7 |
| ENST00001093398.1 (215) | protein_coding, **gencode_primary** | ΔE2, skips E4/E5/E6 | exon1-3-7 |

**Practical rule.** Classify a transcript by whether it contains 51,225,218–51,225,598. Don't rely on the ID list: the list depends on the GTF release, and the run's GTF was not found in this repo.
- For a per-cell D2 fraction, ignore transcript IDs.
- Count reads with an **exon2→exon3** junction (51,225,598 → 51,225,803) against reads with an **exon1→exon3** junction (51,225,155 → 51,225,803).
- D2 fraction = skip / (skip + include).
- Both junctions share the exon 3 acceptor, so both need a read of the same length. Transcript-level EM (IsoQuant/oarfish in scnanoseq) instead spreads truncated reads that start in exon 3 or later across FL and ΔE2 models.

## 4. Does 3′ bias hurt exon-2 detection? Distance from exon 2 to the poly(A) end

Distances below are measured to the annotated poly(A) site, so add the poly(A) tail. Derived from the exon tables above [E1, U1].

| what the read must reach | MANE 3′ end (51,240,016) | extended 3′ UTR (51,241,438; 421133.7 / 921670 / 1142014) |
|---|---|---|
| exon 3 acceptor (the junction that decides include vs skip) | **1,005 nt** + an anchor (≥~20–30 nt into exon 2 or exon 1) | **2,427 nt** |
| rs12459419 | 1,383 nt | 2,805 nt |
| 5′ end of exon 2 | 1,386 nt | 2,808 nt |
| whole FL / ΔE2 molecule (MANE end) | 1,462 / 1,081 nt (NM_001772.4 / NM_001082618.2) | 2,884 / 2,503 nt |

**Implications:**
- **Only reads ≥~1.03 kb (cDNA excluding poly(A) and adapters) inform exon 2.** Reads that stop in exons 3–7 count toward CD33 gene counts but say nothing about exon 2.
  - Expect a large uninformative fraction. Measure it per sample: the share of CD33 reads whose 5′ end reaches ≤51,225,803.
  - Report how many informative reads each cell has. Most cells will have 0–1, so pool cells by cluster (blast vs normal myeloid) or use a beta-binomial model rather than per-cell ratios.
- **Check which poly(A) site myeloid cells use.** Look at where the read 3′ ends cluster (51,240,016 vs 51,241,438). With the distal site, informative reads must be ~2.4 kb, and yield will drop sharply.
- **Bias between forms is small but not zero.** The junction-distance requirement is the same for both, but whole ΔE2 molecules are 381 nt shorter. Under PCR or length bias, ΔE2 may be slightly over-represented among long reads. The junction count is still the fairest estimator.
- **Alignment risk:**
  - The exon-1 anchor is ≤92 nt, and intron 1 is 62 nt.
  - Inspect soft-clipping at 51,225,080–51,225,155 and run minimap2 with `--junc-bed` (annotated junctions).
  - Otherwise ΔE2 reads may be clipped and miscounted.

## 5. Backup splicing events (2–3), ranked

Distances are from the canonical transcript to the annotated poly(A) site, computed from Ensembl 116 exon tables [E1].

| rank | event | pediatric-AML evidence | distance from 3′ end | measurability | verdict |
|---|---|---|---|---|---|
| **1** | **WT1 ±KTS** (9-nt alternative 5′ ss at the end of exon 9) and **±exon 5** (17 aa, 51 nt; chr11:32,416,490–32,416,540) on ENST00000452863.10 (3,031 nt, − strand) | WT1 is overexpressed in most AML and is an MRD marker. COG (pediatric, n = 790): synonymous rs16754 raises WT1 mRNA and predicts better OS [L9]. WT1 expression alone was not prognostic in COG (n = 155) [L10]. Isoform-level: four ±5/±KTS variants quantified in AML/CML, with +5/+KTS dominant [L11]. Short −exon-5 isoforms drive cytarabine resistance (in vitro/primary, not pediatric-specific) [L12]. No pediatric isoform-outcome study found. | KTS donor ~1.40–1.50 kb; exon 5 ~1.84–1.89 kb | **Moderate.** Same read-length regime as CD33 exon 2 (KTS) or worse (exon 5). A 9-nt KTS difference is close to nanopore indel noise; needs a junction-aware aligner. Expressed in blasts, ~absent in normal myeloid cells, so a blast-only readout (no within-patient normal contrast). | Best biology fit; feasible if WT1 is well expressed in PALM blasts. |
| **2** | **MECOM**: EVI1 vs MDS1-EVI1 (alternative promoter / first exons); EVI1-Δ324 (internal deletion) | EVI1 overexpressed in ~9–10% of pediatric AML. Enriched in KMT2A-r, −7 and M6/M7. Worse 4-y pEFS (28% vs 44%) but not independent [L13]. Poor prognosis in pediatric KMT2A-MLLT3 [L14]. Isoforms differ in function (EVI1-145kDa vs Δ324 vs MDS1-EVI1) [L15]. SF3B1-driven EVI1 +6 aa mis-splicing in inv(3) (adult) [L16]. | MDS1/EVI1 5′ exons ~4.6–5.5 kb; every exon junction lies ≥1.5 kb from the 3′ end (17-exon, 5,462-nt canonical ENST00000651503.2, last exon 1,537 nt). Δ324 splice sites not mapped to coordinates here. | **Poor.** Far from the 3′ end. Only ~10% of patients express EVI1, so check PALM subtypes first. | Strong pediatric hook, weak measurability; keep only if a PALM sample is EVI1+ / KMT2A-r. |
| **3** | **CD33 terminal exon: exon 7 vs "7a"** (ENST00000391796; 7a = 51,235,823–51,235,966) | No pediatric AML clinical data found. Same gene and cells as the main story. Changes the cytoplasmic C-terminus (CDS ends in 7a). Lamba's PGx6 SNP set includes further CD33 SNPs [L8]. | **0 nt**: it is the 3′ terminal exon | **Excellent.** Every read reports it, even short ones. | Internal technical control for isoform calling and cell-type contrast. Present it as exploratory, not clinical. |

**Deprioritised (with reason):**
- **CD47 isoforms 1–4:** the alternative cytoplasmic-tail exons (32/25/33 nt) sit ~4.2 kb upstream of the poly(A) site, behind a 4,202-nt 3′ UTR. Not measurable. AML evidence is gene-level only.
- **MCL1-L/S** (exon 2 skip): ~2.9–3.2 kb from the 3′ end. Poor.
- **BCL2L1 xL/xS** (alternative 5′ ss in exon 2): ~1.6–2.3 kb. Marginal; venetoclax relevance is adult-centred.
- **BCL2 α/β:** canonical mRNA 6.9 kb; no AML isoform evidence found.
- **IL3RA/CD123:** the whole mRNA is 1,541 nt, so any event is measurable. No isoform-level AML literature was found in PubMed [search: IL3RA/CD123 splice variant isoform leukemia → 0 hits]. Worth a data-driven look, not a literature hook.

## 6. Open points

- **Which GTF did the scnanoseq run use?** No GENCODE/Ensembl version string was found in this repo. Check the run's `params.gtf` / `pipeline_info`. That decides whether §3a or §3b applies.
- **MANE flag:** the Ensembl overlap endpoint tags ENST00000262262 MANE_Select, but on "previous version 4". The exons and the RefSeq NM_001772.4 match are exact.
- **CD33m naming:** Pérez-Oliva/Hernández-Caselles call the V-domain-less isoform "CD33m" [L2, L4]. This is the same molecule as D2-CD33.
- **ΔE2 protein on the cell surface:** in primary AML, surface CD33^D2 is minimal; it is mostly intracellular [L17, L18]. So D2 fraction lowers GO-epitope density rather than adding a new surface target.

## Sources

**Primary data:**
- [E1] Ensembl REST release 116, GRCh38: `lookup/symbol/homo_sapiens/CD33?expand=1` (also WT1, MECOM, IL3RA, CD47, MCL1, BCL2L1, BCL2). https://rest.ensembl.org
- [E2] Ensembl REST `variation/human/rs12459419` → 19:51225221 C/A/G/T, missense_variant.
- [E3] Ensembl REST `overlap/id/ENSG00000105383?feature=transcript` (tags, TSL); `xrefs/id/ENST00000262262` → NM_001772.4 (1462M); `xrefs/id/ENST00000421133` → NM_001082618.2.
- [U1] UCSC Genome Browser API, `getData/track` for hg38 `wgEncodeGencodeCompV32/V39/V44/V47/V48`, chr19:51,217,000–51,244,000. https://api.genome.ucsc.edu
- [D1] NCBI dbSNP Variation API, `refsnp/12459419` (NC_000019.10:g.51225221C>T; NM_001772.4:c.41C>T p.Ala14Val; NM_001082618.2:c.37+66C>T).

**Literature (PubMed):**
- [L1] Lamba JK et al. *J Clin Oncol* 2017;35:2674-2682. CD33 splicing polymorphism determines GO response… COG AAML0531. PMID 28644774, doi:10.1200/JCO.2016.71.2513
- [L2] Hernández-Caselles T et al. *J Leukoc Biol* 2006;79:46. Two CD33 isoforms by alternative splicing. PMID 16380601, doi:10.1189/jlb.0205096
- [L3] Malik M et al. *Hum Mol Genet* 2015;24:3557-70. Genetics of CD33 in AD and AML (exon-2 skipping in AML leukocytes; intron-1 retention; ~25% FL drop per T allele). PMID 25762156, doi:10.1093/hmg/ddv092
- [L4] Pérez-Oliva AB et al. *Glycobiology* 2011;21:757. CD33M and CD33m isoforms. PMID 21278227, doi:10.1093/glycob/cwq220
- [L5] Lamba JK et al. *Leuk Lymphoma* 2018;59:2250-2253. CD33 splicing SNP regulates CD33 in normal regenerating monocytes. PMID 29320902, doi:10.1080/10428194.2017.1421756
- [L6] Gale RE et al. *Blood* 2018;131:468-471. No evidence the CD33 splicing SNP affects GO response in younger adults (UK MRC/NCRI). PMID 29229596, doi:10.1182/blood-2017-08-802157
- [L7] Stanchina M et al. *J Hematol Oncol* 2019;12:85. CD33 splice-site genotype not associated with SGN-CD33A outcomes. PMID 31439003, doi:10.1186/s13045-019-0771-0
- [L8] Chauhan L et al. *JCO Precis Oncol* 2019;3. CD33_PGx6_Score predicts GO response in childhood AML (COG). PMID 32914031, doi:10.1200/PO.18.00387
- [L9] Ho PA et al. *J Clin Oncol* 2011;29:704. WT1 SNP rs16754 and outcome in pediatric AML (COG). PMID 21189390, doi:10.1200/JCO.2010.31.9327
- [L10] Noronha SA et al. *Pediatr Blood Cancer* 2009;53:1136. WT1 expression at diagnosis does not predict survival in pediatric AML (COG). PMID 19618455, doi:10.1002/pbc.22142
- [L11] Lopotová T et al. *Blood Cells Mol Dis* 2012;49:41-7. Four major WT1 splicing variants by RT-qPCR in AML/CML. PMID 22555024, doi:10.1016/j.bcmd.2012.04.001
- [L12] Allen B et al. *Br J Haematol* 2024;205:207-219. HOXA3 upregulation by isoform-specific WT1 drives chemo-resistance in AML. PMID 38867543, doi:10.1111/bjh.19563
- [L13] Balgobind BV et al. *Leukemia* 2010;24:942. EVI1 overexpression in distinct subtypes of pediatric AML. PMID 20357826, doi:10.1038/leu.2010.47
- [L14] Matsuo H et al. *Haematologica* 2014;99:e225-7. EVI1 overexpression is a poor prognostic factor in pediatric MLL-AF9 AML. PMID 25015941, doi:10.3324/haematol.2014.107128
- [L15] Maicas M et al. *BBA Gene Regul Mech* 2017;1860:721. MECOM isoforms regulate their own transcription. PMID 28391050, doi:10.1016/j.bbagrm.2017.03.007
- [L16] Tanaka A et al. *Blood* 2022;140:875-888. Aberrant EVI1 splicing contributes to EVI1-rearranged leukemia (SF3B1). PMID 35709354, doi:10.1182/blood.2021015325
- [L17] Gbadamosi MO et al. *Future Oncol* 2021;17:263-277. Novel CD33 antibodies… CD33^D2 minimal on primary AML cell surface. PMID 33356566, doi:10.2217/fon-2020-0746
- [L18] Siddiqui SS et al. *J Biol Chem* 2017;292:15312-15320. AD-protective CD33 splice variant diverted to an intracellular pool. PMID 28747436, doi:10.1074/jbc.M117.799346

First authors, volumes and pages are from PubMed esummary (retrieved 2026-12-19).
