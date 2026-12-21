#!/usr/bin/env python3
"""Append expanded-S1 Batch B locus candidates to genes_table.csv reproducibly."""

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
    "Eucalyptus grandis": "GCF_016545825.1",
    "Vitis vinifera": "GCF_030704535.1",
    "Populus trichocarpa": "GCF_000002775.5",
}


def strict_hits(assembly: str, pfam: str) -> set[str]:
    path = DATA / "hmm_results" / f"{assembly}.{pfam}.tbl"
    return {
        line.split()[0]
        for line in path.read_text().splitlines()
        if line and not line.startswith("#")
    }


def permissive_domains(pfam: str) -> dict[str, dict[str, float]]:
    path = DATA / "hmm_results" / f"batch_b_candidates.{pfam}.domtbl"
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


def blast_results() -> dict[str, dict[str, str]]:
    output = {}
    for line in (DATA / "batch_b_candidates_vs_arabidopsis.blastp.tsv").read_text().splitlines():
        f = line.split("\t")
        output[f[0]] = {
            "blast_identity_pct": f[2],
            "blast_alignment_length": f[3],
            "blast_query_coverage_pct": f[6],
            "blast_evalue": f[7],
            "blast_bitscore": f[8],
        }
    return output


def assembly_metadata() -> dict[str, dict[str, str]]:
    output = {}
    for species, accession in ASSEMBLIES.items():
        with zipfile.ZipFile(DATA / f"{accession}.zip") as archive:
            report = json.loads(
                archive.read("ncbi_dataset/data/assembly_data_report.jsonl").decode()
            )
        assembly = report.get("assemblyInfo", {})
        annotation = report.get("annotationInfo", {})
        output[species] = {
            "assembly_accession": accession,
            "assembly_name": assembly.get("assemblyName", ""),
            "assembly_level": assembly.get("assemblyLevel", ""),
            "annotation_name": annotation.get("name", ""),
            "annotation_release_date": annotation.get("releaseDate", ""),
            "assembly_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{accession}/",
            "source_database": "NCBI RefSeq protein annotation",
        }
    return output


def candidate_records() -> list[dict[str, object]]:
    output = []
    with (DATA / "batch_b_candidate_records.gp").open() as handle:
        for record in SeqIO.parse(handle, "genbank"):
            species = record.annotations.get("organism", "")
            if species not in ASSEMBLIES:
                continue
            cds = next(feature for feature in record.features if feature.type == "CDS")
            source = next((feature for feature in record.features if feature.type == "source"), None)
            q = cds.qualifiers
            gene = q.get("gene", [""])[0]
            locus = q.get("locus_tag", [""])[0] or gene
            gene_id = next(
                (x.split(":", 1)[1] for x in q.get("db_xref", []) if x.startswith("GeneID:")),
                "",
            )
            coded_by = q.get("coded_by", [""])[0]
            match = re.search(r"(?:complement\()?([NX][MR]_\d+\.\d+)", coded_by)
            output.append(
                {
                    "species": species,
                    "protein": record.id,
                    "protein_length_aa": len(record.seq),
                    "description": record.description,
                    "gene_symbol": gene,
                    "locus_id": locus,
                    "ncbi_gene_id": gene_id,
                    "transcript": match.group(1) if match else "",
                    "chromosome": source.qualifiers.get("chromosome", [""])[0] if source else "",
                }
            )
    return output


def main() -> None:
    with (ROOT / "genes_table.csv").open(newline="") as handle:
        reader = csv.DictReader(handle)
        columns = list(reader.fieldnames or [])
        existing = [row for row in reader if row["species"] not in ASSEMBLIES]
    if len(existing) != 28:
        raise RuntimeError(f"Expected 28 pre-Batch-B rows, found {len(existing)}")

    metadata = assembly_metadata()
    strict = {
        species: {pfam: strict_hits(accession, pfam) for pfam in ("PF01488", "PF08501")}
        for species, accession in ASSEMBLIES.items()
    }
    pf14 = permissive_domains("PF01488")
    pf85 = permissive_domains("PF08501")
    blast = blast_results()
    grouped: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for record in candidate_records():
        grouped[(str(record["species"]), str(record["locus_id"]), str(record["ncbi_gene_id"]))].append(record)

    rows = []
    absent = {"full_evalue": "", "full_score": "", "domain_ievalue": "", "domain_score": ""}
    for (species, locus, gene_id), isoforms in sorted(grouped.items()):
        dual = [
            r for r in isoforms
            if r["protein"] in strict[species]["PF01488"]
            and r["protein"] in strict[species]["PF08501"]
        ]
        included = bool(dual)
        representative = max(
            dual if dual else isoforms,
            key=lambda r: (int(r["protein_length_aa"]), str(r["protein"])),
        )
        protein = str(representative["protein"])
        p14, p85 = pf14.get(protein, absent), pf85.get(protein, absent)
        reason = (
            "Included: at least one isoform passes Pfam gathering thresholds for both PF01488 "
            "and PF08501; NCBI annotation and BLASTP to Arabidopsis SDH agree."
            if included else
            "Excluded from target set: annotated and BLAST-supported as DHQD/SDH, but no "
            "isoform passes both pre-registered Pfam gathering thresholds."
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
            "all_candidate_transcripts": ";".join(sorted({str(x["transcript"]) for x in isoforms if x["transcript"]})),
            "all_candidate_proteins": ";".join(sorted(str(x["protein"]) for x in isoforms)),
            "candidate_isoform_count": len(isoforms),
            "chromosome": representative["chromosome"],
            "homeolog_status": "not applicable",
            "pf01488_accession": "PF01488.27",
            "pf01488_ga_score": 24.3,
            "pf01488_strict_pass": protein in strict[species]["PF01488"],
            "pf01488_full_evalue": p14["full_evalue"],
            "pf01488_full_score": p14["full_score"],
            "pf01488_best_domain_ievalue": p14["domain_ievalue"],
            "pf01488_best_domain_score": p14["domain_score"],
            "pf08501_accession": "PF08501.18",
            "pf08501_ga_score": 27.0,
            "pf08501_strict_pass": protein in strict[species]["PF08501"],
            "pf08501_full_evalue": p85["full_evalue"],
            "pf08501_full_score": p85["full_score"],
            "pf08501_best_domain_ievalue": p85["domain_ievalue"],
            "pf08501_best_domain_score": p85["domain_score"],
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

    counts = defaultdict(int)
    for row in rows:
        if row["target_status"] == "included":
            counts[row["species"]] += 1
    for row in rows:
        row["included_sdh_loci_in_species"] = counts[row["species"]]
        row["paralog_status"] = (
            "single identified target locus" if counts[row["species"]] == 1
            else "member of multi-locus SDH candidate family"
        ) if row["target_status"] == "included" else "excluded candidate"
        for column in columns:
            row.setdefault(column, "")

    with (ROOT / "genes_table.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(existing + rows)


if __name__ == "__main__":
    main()
