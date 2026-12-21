# Project brief

## Project

Master's thesis: cis-regulatory elements in plant shikimate dehydrogenase (SDH) gene promoters and their agreement with public expression data.

## Target gene

Analyze only plant shikimate dehydrogenase (EC 1.1.1.25), including the plant bifunctional DHQD/SDH protein where applicable. Candidate proteins must be checked for the expected shikimate-dehydrogenase domain architecture, including Pfam PF01488 and the Shikimate_dh_N region as appropriate.

Exclude sorbitol dehydrogenases, succinate dehydrogenases, and unrelated proteins annotated only by an ambiguous “SDH” abbreviation.

## Species

The scope was expanded from three to ten species by user decisions after the first S1 pass:

1. *Arabidopsis thaliana*
2. *Oryza sativa*
3. *Camellia sinensis*
4. *Nicotiana tabacum*
5. *Cornus officinalis*
6. *Pinus taeda*
7. *Eucalyptus grandis*
8. *Fragaria vesca*
9. *Vitis vinifera*
10. *Populus trichocarpa*

Exact reference assemblies, annotation releases, cultivars/subspecies, database versions, locus identifiers, and source URLs must be verified and recorded during S1. No assembly or locus identifier may be inferred without a source. For allotetraploid *N. tabacum*, distinguish candidate homeologs from ordinary paralogs where the available assembly and annotation support that distinction.

## Objectives

1. Identify all SDH genes in the chosen species and extract promoters (2000 bp, strand-aware).
2. Predict cis-regulatory elements with PlantCARE and a JASPAR 2024 plant PWM scan, then classify them by function.
3. Compare element composition among paralogs and among candidate orthologs.
4. Test, against suitable public expression data, whether predicted element classes match observed responses.
5. Summarize which predictions are supported, not supported, or inconclusive.

## Pre-registered hypotheses

- **H1:** Wound/JA-related elements (W-box, CGTCA/TGACG motifs, and pre-classified MYB sites) are associated with induction under wounding or methyl jasmonate/JA treatment.
- **H2:** ABA-related elements (ABRE) are associated with induction under ABA, drought, or salt treatment.
- **H3:** Light-related elements (including G-box, GT1-motif, and Box 4) are associated with expression differences between light and dark or between documented light conditions.
- **H0 for each hypothesis:** Presence of the relevant element class is not associated with the expression response.

Every hypothesis must be reported, including failed or inconclusive tests. Motifs and conditions not specified above are descriptive or exploratory and must be labeled accordingly.

## Evidence labels

Keep these categories separate in tables, figures, and prose:

- **In-silico prediction:** sequence-, motif-, domain-, orthology-, or model-based result.
- **Experimental evidence:** result directly reported by a public experiment or peer-reviewed source.
- **Interpretation:** synthesis connecting predictions with expression observations.

## General operating rules

- Follow stages S0–S8 and stop at every stage gate until the user replies `GO`.
- Obtain pre-flight approval for any large task under the project cost definition.
- Never invent genes, accessions, measurements, statistics, or references.
- Verify references by DOI or authoritative source; otherwise mark them `UNVERIFIED`.
- Preserve contradictory and null results. Do not tune parameters after viewing results merely to obtain significance.
- Keep `RUN_LOG.md` current with actions, sources, versions, token estimates, and user decisions.
- Do not start S5 downloads until candidate expression datasets have been listed and selected by the user.
