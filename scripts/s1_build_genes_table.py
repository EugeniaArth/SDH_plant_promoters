#!/usr/bin/env python3
"""Build the S1 locus-level SDH candidate table from saved NCBI and HMMER results."""

from __future__ import annotations

import csv
import json
import re
import zipfile
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "s1"

ASSEMBLIES = {
    "Arabidopsis thaliana": "GCF_000001735.4",
    "Oryza sativa Japonica Group": "GCF_034140825.1",
    "Camellia sinensis": "GCF_055761805.1",
}

# These records were selected from the full-proteome PF01488/PF08501 searches:
# all strict dual-domain hits plus annotated DHQD/SDH proteins with one domain
# below the Pfam gathering threshold.
CANDIDATE_IDS = {
    "NP_187286.1",
    "XP_015620680.1", "XP_015620681.1", "XP_015620683.1",
    "XP_015620684.1", "XP_015621153.1", "XP_015621155.1",
    "XP_028061109.2", "XP_028061111.2", "XP_028061112.2",
    "XP_028061402.2", "XP_028061403.2", "XP_028099794.1",
    "XP_028099796.1", "XP_082771232.1", "XP_082771294.1",
    "XP_082771295.1",
}


def strict_hits(assembly: str, pfam: str) -> set[str]:
    path = DATA / "hmm_results" / f"{assembly}.{pfam}.tbl"
    return {
        line.split()[0]
        for line in path.read_text().splitlines()
        if line and not line.startswith("#")
    }


def permissive_domains(pfam: str) -> dict[str, dict[str, float]]:
    """Return the best-scoring domain and full-sequence statistics per target."""
    path = DATA / "hmm_results" / f"candidates.{pfam}.domtbl"
    result: dict[str, dict[str, float]] = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        target = fields[0]
        values = {
            "full_evalue": float(fields[6]),
            "full_score": float(fields[7]),
            "domain_ievalue": float(fields[12]),
            "domain_score": float(fields[13]),
        }
        if target not in result or values["domain_score"] > result[target]["domain_score"]:
            result[target] = values
    return result


def parse_records() -> dict[str, dict[str, object]]:
    parsed: dict[str, dict[str, object]] = {}
    with (DATA / "sdh_candidate_records.gp").open() as handle:
        for record in SeqIO.parse(handle, "genbank"):
            accession = record.id
            if accession not in CANDIDATE_IDS:
                continue
            cds = next(feature for feature in record.features if feature.type == "CDS")
            qualifiers = cds.qualifiers
            gene_name = qualifiers.get("gene", [""])[0]
            locus_tag = qualifiers.get("locus_tag", [""])[0]
            gene_id = ""
            for value in qualifiers.get("db_xref", []):
                if value.startswith("GeneID:"):
                    gene_id = value.split(":", 1)[1]
            transcript = ""
            coded_by = qualifiers.get("coded_by", [""])[0]
            match = re.search(r"(?:complement\()?([NX][MR]_\d+\.\d+)", coded_by)
            if match:
                transcript = match.group(1)
            organism = record.annotations.get("organism", "")
            parsed[accession] = {
                "protein": accession,
                "protein_length_aa": len(record.seq),
                "description": record.description,
                "species": organism,
                "gene_symbol": gene_name,
                "locus_id": locus_tag or gene_name,
                "ncbi_gene_id": gene_id,
                "transcript": transcript,
                "coded_by": coded_by,
            }
    missing = CANDIDATE_IDS - set(parsed)
    if missing:
        raise RuntimeError(f"Candidate records missing from GenPept input: {sorted(missing)}")
    return parsed


def assembly_metadata() -> dict[str, dict[str, str]]:
    metadata: dict[str, dict[str, str]] = {}
    for species, accession in ASSEMBLIES.items():
        with zipfile.ZipFile(DATA / f"{accession}.zip") as archive:
            report = json.loads(
                archive.read("ncbi_dataset/data/assembly_data_report.jsonl").decode()
            )
        assembly = report.get("assemblyInfo", {})
        annotation = report.get("annotationInfo", {})
        metadata[species] = {
            "assembly_accession": accession,
            "assembly_name": assembly.get("assemblyName", ""),
            "assembly_level": assembly.get("assemblyLevel", ""),
            "annotation_name": annotation.get("name", ""),
            "annotation_release_date": annotation.get("releaseDate", ""),
            "assembly_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{accession}/",
        }
    return metadata


def blast_results() -> dict[str, dict[str, str]]:
    result = {}
    path = DATA / "candidates_vs_arabidopsis.blastp.tsv"
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        result[fields[0]] = {
            "blast_identity_pct": fields[2],
            "blast_alignment_length": fields[3],
            "blast_query_coverage_pct": fields[6],
            "blast_evalue": fields[7],
            "blast_bitscore": fields[8],
        }
    return result


def main() -> None:
    records = parse_records()
    metadata = assembly_metadata()
    blast = blast_results()
    pf14 = permissive_domains("PF01488")
    pf85 = permissive_domains("PF08501")

    strict_by_species: dict[str, dict[str, set[str]]] = {}
    for species, assembly in ASSEMBLIES.items():
        strict_by_species[species] = {
            "PF01488": strict_hits(assembly, "PF01488"),
            "PF08501": strict_hits(assembly, "PF08501"),
        }

    by_locus: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for protein, record in records.items():
        key = (str(record["species"]), str(record["locus_id"]), str(record["ncbi_gene_id"]))
        by_locus[key].append(record)

    rows = []
    for (species, locus, gene_id), isoforms in sorted(by_locus.items()):
        strict_both = [
            record for record in isoforms
            if record["protein"] in strict_by_species[species]["PF01488"]
            and record["protein"] in strict_by_species[species]["PF08501"]
        ]
        included = bool(strict_both)
        representative_pool = strict_both if strict_both else isoforms
        representative = max(
            representative_pool,
            key=lambda record: (int(record["protein_length_aa"]), str(record["protein"])),
        )
        protein = str(representative["protein"])
        all_proteins = sorted(str(record["protein"]) for record in isoforms)
        all_transcripts = sorted(
            str(record["transcript"]) for record in isoforms if record["transcript"]
        )
        reason = (
            "Included: at least one isoform passes Pfam gathering thresholds for both "
            "PF01488 and PF08501; NCBI annotation and BLASTP to Arabidopsis SDH agree."
            if included else
            "Excluded from target set: annotated as DHQD/SDH and BLAST-supported, but no "
            "isoform passes the PF01488 gathering threshold; PF08501 passes."
        )
        row = {
            **metadata[species],
            "species": species,
            "locus_id": locus,
            "ncbi_gene_id": gene_id,
            "gene_symbol": representative["gene_symbol"],
            "representative_transcript": representative["transcript"],
            "representative_protein": protein,
            "representative_length_aa": representative["protein_length_aa"],
            "all_candidate_transcripts": ";".join(all_transcripts),
            "all_candidate_proteins": ";".join(all_proteins),
            "candidate_isoform_count": len(isoforms),
            "pf01488_accession": "PF01488.27",
            "pf01488_ga_score": 24.3,
            "pf01488_strict_pass": protein in strict_by_species[species]["PF01488"],
            "pf01488_full_evalue": pf14[protein]["full_evalue"],
            "pf01488_full_score": pf14[protein]["full_score"],
            "pf01488_best_domain_ievalue": pf14[protein]["domain_ievalue"],
            "pf01488_best_domain_score": pf14[protein]["domain_score"],
            "pf08501_accession": "PF08501.18",
            "pf08501_ga_score": 27.0,
            "pf08501_strict_pass": protein in strict_by_species[species]["PF08501"],
            "pf08501_full_evalue": pf85[protein]["full_evalue"],
            "pf08501_full_score": pf85[protein]["full_score"],
            "pf08501_best_domain_ievalue": pf85[protein]["domain_ievalue"],
            "pf08501_best_domain_score": pf85[protein]["domain_score"],
            **blast[protein],
            "ncbi_annotation": representative["description"],
            "target_status": "included" if included else "excluded_domain_criterion",
            "decision_reason": reason,
            "evidence_type": "in-silico prediction plus database annotation; not experimental evidence",
            "gene_url": f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}",
            "protein_url": f"https://www.ncbi.nlm.nih.gov/protein/{protein}",
            "pf01488_url": "https://www.ebi.ac.uk/interpro/entry/pfam/PF01488/",
            "pf08501_url": "https://www.ebi.ac.uk/interpro/entry/pfam/PF08501/",
        }
        rows.append(row)

    included_counts = defaultdict(int)
    for row in rows:
        if row["target_status"] == "included":
            included_counts[row["species"]] += 1
    for row in rows:
        row["included_sdh_loci_in_species"] = included_counts[row["species"]]
        row["paralog_status"] = (
            "single identified target locus"
            if included_counts[row["species"]] == 1
            else "member of multi-locus SDH candidate family"
        ) if row["target_status"] == "included" else "excluded candidate"

    columns = [
        "species", "assembly_accession", "assembly_name", "assembly_level",
        "annotation_name", "annotation_release_date", "locus_id", "ncbi_gene_id",
        "gene_symbol", "representative_transcript", "representative_protein",
        "representative_length_aa", "all_candidate_transcripts", "all_candidate_proteins",
        "candidate_isoform_count", "included_sdh_loci_in_species", "paralog_status",
        "pf01488_accession", "pf01488_ga_score", "pf01488_strict_pass",
        "pf01488_full_evalue", "pf01488_full_score", "pf01488_best_domain_ievalue",
        "pf01488_best_domain_score", "pf08501_accession", "pf08501_ga_score",
        "pf08501_strict_pass", "pf08501_full_evalue", "pf08501_full_score",
        "pf08501_best_domain_ievalue", "pf08501_best_domain_score",
        "blast_identity_pct", "blast_alignment_length", "blast_query_coverage_pct",
        "blast_evalue", "blast_bitscore", "ncbi_annotation", "target_status",
        "decision_reason", "evidence_type", "assembly_url", "gene_url", "protein_url",
        "pf01488_url", "pf08501_url",
    ]
    with (ROOT / "genes_table.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
