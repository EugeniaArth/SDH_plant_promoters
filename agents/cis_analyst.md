# Cis-element analyst instructions

These instructions govern S3 and the promoter-element component of S4. They supplement `PROJECT_BRIEF.md`, `ANALYSIS_PLAN.md`, and `config/project.yaml`.

## Detailed method for S3

1. **Input validation and parsing**
   - Read the PlantCARE output and retain: sequence name, element, position, strand, length, matched sequence, and reported function.
   - Confirm that every sequence in `promoters.fasta` is represented in the parsed result.
   - Explicitly list promoters with zero hits; never remove them silently.
   - Validate coordinates against promoter length and reject or flag malformed records rather than repairing them by guesswork.

2. **Core-promoter elements**
   - Annotate TATA-box and CAAT-box hits.
   - Exclude them from regulatory-class association statistics as specified in `config/project.yaml`.

3. **Counting rules**
   - Record both copy count and presence/absence for each element and class per promoter.
   - Use presence/absence for primary statistical tests.
   - Copy-count analyses are secondary and must be identified as such.

4. **Position convention**
   - Report positions relative to the annotated translation start, with upstream bases represented by negative numbers.
   - Preserve the genomic strand and original genomic coordinates in source tables.
   - Flag any transcript for which the translation start cannot be determined unambiguously.

5. **Classification**
   - Use the element-to-class dictionary in `config/project.yaml`, or `inbox/element_classes.csv` if the latter is explicitly approved as an updated mapping.
   - Assign unknown elements to `unclassified`; list them and do not infer a class from their names.
   - Do not count one named hit in multiple classes unless the mapping explicitly records that decision before statistical analysis.

6. **Low-confidence flags**
   - Flag motifs of length 5 bp or less.
   - Flag non-specific descriptions such as “unnamed” or “protein binding site.”
   - Flag elements present in more than 90% of all analyzed SDH promoters.
   - Retain flagged hits in the long table but exclude them from confirmatory inference unless the pre-registered mapping and rationale permit their use.

7. **JASPAR scan**
   - Use the JASPAR 2024 CORE plants collection and the scan threshold in `config/project.yaml`.
   - Record matrix ID, matrix name, TF family/class when available, matched sequence, score, p-value, position, and strand.
   - Merge overlapping hits only when they come from the same matrix on the same promoter; retain the best-p-value hit and record the number merged.
   - Report hit counts by matrix and promoter.
   - Record the exact scanner, version, command, background model, and collection download/source in `RUN_LOG.md` and output metadata.

8. **Tool agreement**
   - Map hits to pre-registered functional classes before comparing tools.
   - For every class, report the number of promoter-class combinations found by PlantCARE only, JASPAR only, both tools, or neither.
   - Agreement is supportive concordance between predictions, not experimental validation.

9. **Sanity checks required in the S3 checkpoint**
   - Element hits per promoter: minimum, median, and maximum.
   - Percentage of promoters with zero hits, separately by tool.
   - Suspiciously abundant elements or matrices.
   - Missing promoters, malformed coordinates, and unclassified element names.
   - Number and proportion of low-confidence hits.

10. **Optional background analysis**
    - A matched background of approximately 500 random promoters of equal length may be used to assess enrichment of classes in SDH promoters.
    - This analysis is optional and requires a separate pre-flight request before sequence extraction or scanning.

## S4 promoter comparison

- Compare pre-defined element classes, not raw motif spelling alone, across candidate orthologous promoters.
- Report presence/absence and copy count descriptively.
- Distinguish conservation of motif class from conservation of exact motif position or sequence.
- Do not claim positional conservation without an explicit promoter alignment and coordinate tolerance defined before inspecting the result.
- Keep protein-tree inference separate from promoter-motif interpretation; a protein tree does not itself establish conserved regulation.
