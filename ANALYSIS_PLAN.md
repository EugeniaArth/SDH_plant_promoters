# Pre-registered analysis plan

**Stage:** S0 — scope and pre-registration  
**Status:** amended after the initial S1 pass; re-frozen when amended S0 is approved  
**Species:** *Arabidopsis thaliana*, *Oryza sativa*, *Camellia sinensis*, *Nicotiana tabacum*, *Cornus florida*, *Pinus taeda*, *Eucalyptus grandis*, *Fragaria vesca*, *Vitis vinifera*, *Populus trichocarpa*

## 1. Scope

The target is plant shikimate dehydrogenase (EC 1.1.1.25), including the plant bifunctional DHQD/SDH enzyme where applicable. Candidate identification must use sequence similarity plus domain-architecture checks, including Pfam PF01488 and the expected Shikimate_dh_N region where appropriate. Sorbitol dehydrogenase, succinate dehydrogenase, and unrelated “SDH” abbreviations are excluded.

Reference assemblies already frozen during the first S1 pass remain in force for Arabidopsis, rice, and tea. Assemblies and annotations for the seven added species must be verified from authoritative sources and frozen during the expanded S1. Subspecies, cultivar, ecotype, provenance, and assembly choice must be reported whenever available because those choices can alter loci and promoter coordinates. For allotetraploid *Nicotiana tabacum*, homeologs must be distinguished from ordinary paralogs when supported by the selected assembly and annotation.

## 2. Promoter definition

- Primary analysis: 2000 bp immediately upstream of the annotated translation start, extracted strand-aware.
- Sensitivity analysis: the corresponding 1500 bp upstream interval.
- Position is expressed relative to the translation start; upstream positions are negative.
- If a window crosses a verified chromosome/scaffold boundary, shorten and flag it.
- Retain overlaps with neighboring genes in the primary sequence set, but record the overlapping locus, overlap length, orientation, and affected interval. Do not silently clip overlaps.
- If alternative transcripts have different translation starts, select a canonical transcript only according to the chosen annotation source's documented canonical rule. If no such rule exists, retain the ambiguity and predefine a reproducible transcript-selection rule before extraction.

## 3. Conditions and hypotheses

### Confirmatory hypotheses

- **H1 — wound/JA:** presence of the pre-classified wound/JA element set (W-box, CGTCA-motif, TGACG-motif, and MYB entries assigned by the controlled dictionary) is associated with induction after wounding or JA/MeJA treatment.
- **H2 — ABA-related stress:** ABRE presence is associated with induction after ABA, drought, or salt treatment.
- **H3 — light:** presence of the pre-classified light element set, including G-box, GT1-motif, and Box 4, is associated with light-versus-dark expression differences. The expected direction depends on the documented experimental contrast and therefore must be fixed per selected dataset before expression values are inspected.

The null hypothesis for each is no association between element presence and the relevant expression response.

SA, cold, pathogen, and other motif-condition links are descriptive or exploratory unless this plan is amended before S3/S5 data inspection. Such amendments must be dated and cannot be presented as original confirmatory hypotheses.

## 4. Cis-element prediction

Use both:

1. PlantCARE annotations, retaining reported motif name, sequence, position, strand, and function.
2. JASPAR 2024 CORE plants PWMs scanned with FIMO at per-hit `p <= 1e-4`.

The exact software versions, matrix collection source, commands, and background model must be logged. The planned background model is estimated from the analyzed promoter set; implementation details must be recorded. Overlapping hits from the same JASPAR matrix on the same promoter are merged by retaining the lowest-p-value hit and recording how many hits were merged.

Primary analyses use functional-class presence/absence per promoter. Copy counts are secondary. TATA-box and CAAT-box are annotated but excluded from class-association tests. Unknown names remain `unclassified`. Motifs of 5 bp or less, non-specific descriptions, and motifs present in more than 90% of all SDH promoters are flagged as low confidence. Tool agreement is prediction concordance, not experimental validation.

## 5. Expression-data selection

Before any S5 download, prepare a candidate-dataset table containing accession, species, tissue, treatment/contrast, time points, replicate structure, platform, processed/raw availability, source URL, and approximate download size. The user must choose datasets before downloading.

For every selected dataset, define the expression contrast and response measure before inspecting association results. Prefer gene-level processed data with biological replication. Technical replicates, time points, transcripts from one locus, and repeated measures are not independent genes.

## 6. Statistical plan

### Primary representation

Element-class presence/absence per promoter. Expression response is the dataset-defined gene-level effect (for example, log2 fold change) or a documented binary induction call. Cross-species pooling is prohibited unless identifiers, contrasts, and effect scales are demonstrably harmonized; otherwise analyze species separately and summarize concordance descriptively.

### Tests

- Fisher exact test: motif-class presence versus binary response.
- Mann–Whitney U test: continuous response in motif-present versus motif-absent genes.
- Spearman correlation: motif-class copy count versus continuous response, as a secondary analysis.

Eligibility rules:

- Fisher: both motif states and both response states must occur.
- Mann–Whitney: at least three independent observations in each group.
- Spearman: at least six independent observations total and at least three distinct values in each variable.

If a rule is not met, report descriptive results and label inference inconclusive; do not substitute a post-hoc test. Given the likely small number of SDH loci, low power is expected and must be stated.

### Multiplicity and effect sizes

Use two-sided tests unless a dataset-specific directional contrast is frozen before values are inspected. Apply Benjamini–Hochberg correction across all eligible confirmatory tests in the defined confirmatory family. The significance threshold is `q < 0.05`; nominal `p < 0.05` alone is not significant.

Report:

- Fisher: odds ratio and confidence interval when estimable;
- Mann–Whitney: rank-biserial correlation;
- Spearman: rho and confidence interval when estimable;
- group sizes and missingness for every test.

No significance test will be performed on a single gene, on technical replicates treated as biological replicates, or on repeated time points treated as independent.

## 7. Decision labels

- **Supported:** the eligible pre-registered test has the pre-specified direction, BH-FDR `q < 0.05`, and a reported effect size.
- **Not supported:** an eligible test with contrasting observations does not meet the FDR criterion or shows the opposite direction. Null and opposite-direction results will be distinguished.
- **Inconclusive:** no suitable dataset; incompatible contrast; insufficient independent observations or variation; unresolved gene mapping; or another eligibility failure.

A PlantCARE/JASPAR hit alone is never experimental support. Agreement between motif prediction and public expression is an interpretation based on separate in-silico and experimental evidence.

## 8. Conservation analysis

For the ten-species comparison, infer a protein alignment and tree in S4 after orthology, paralogy, and—in *N. tabacum*—homeology review. Compare pre-defined promoter element classes across defensible ortholog groups. Class presence across species is descriptive conservation of a regulatory-element class, not proof of homologous motif position. Exact positional conservation requires an explicit promoter alignment and a coordinate tolerance defined before inspecting such results. Do not pool angiosperm and gymnosperm observations as independent replicates without an explicit phylogenetically informed method; otherwise report cross-lineage patterns descriptively.

## 9. Deviations and missing data

Record every deviation, unavailable source, failed mapping, excluded locus, and parameter change in `RUN_LOG.md`. Do not tune thresholds after observing outcomes. If an authoritative source is unreachable, stop and provide manual retrieval instructions. Contradictory findings remain in the results.

## 10. Scope amendment history

- **First post-S1 amendment:** the user expanded the project from three to eight species by adding *Nicotiana tabacum*, *Cornus officinalis*, *Pinus taeda*, *Eucalyptus grandis*, and *Fragaria vesca*.
- **Taxon substitution during expanded S1 metadata review:** *Cornus officinalis* was replaced by *Cornus florida* because the *C. officinalis* assembly source identified through DOI 10.1093/hr/uhaf259 was inaccessible to the agent. The two species are not treated as interchangeable.
- **Second post-S1 amendment:** before the amended S0 was finalized, the user added *Vitis vinifera* and *Populus trichocarpa*, bringing the total to ten species.
- Results already generated for the original three species remain valid under their frozen assemblies, but S1 is not considered complete for the amended scope until all seven added species are processed.
- The hypotheses, promoter windows, motif thresholds, statistical tests, and decision labels were not changed.
- This amendment was made before S2 and before expression-dataset selection, motif scanning, or hypothesis testing.

## 11. Planned outputs by stage

- S1: `genes_table.csv`
- S2: `promoters.fasta`, `coords.csv`
- S3: `cis_elements_long.csv` and presence/count matrices
- S4: protein alignment/tree outputs and promoter-class conservation table
- S5: `expression_matrix.csv` with provenance
- S6: statistical results with effect sizes, BH-FDR, and power limitations
- S7: expression/element heatmap, promoter map, and tree overlay
- S8: staged report sections and wet-lab validation design only
