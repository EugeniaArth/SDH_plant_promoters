#!/usr/bin/env python3
"""Append expanded-S1 Batch A locus candidates to genes_table.csv reproducibly."""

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
ORIGINAL_SPECIES = {
    "Arabidopsis thaliana",
    "Oryza sativa Japonica Group",
    "Camellia sinensis",
}
NCBI_ASSEMBLIES = {
    "Nicotiana tabacum": "GCF_000715075.1",
    "Cornus florida": "GCF_030987335.1",
    "Fragaria vesca": "GCF_000184155.1",
}
PINE_KEY = "GCA_000404065.3.TreeGenes_Pita_v2.01"
PINE_ASSEMBLY = "GCA_000404065.3"
PINE_FASTA_URL = (
    "https://treegenesdb.org/FTP/Genomes/Pita/v2.01/annotation/"
    "Pita.2_01.pep.fa.gz"
)


def strict_hits(key: str, pfam: str) -> set[str]:
    path = DATA / "hmm_results" / f"{key}.{pfam}.tbl"
    return {
        line.split()[0]
        for line in path.read_text().splitlines()
        if line and not line.startswith("#")
    }


def permissive_domains(pfam: str) -> dict[str, dict[str, float]]:
    path = DATA / "hmm_results" / f"batch_a_candidates.{pfam}.domtbl"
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
    result = {}
    path = DATA / "batch_a_candidates_vs_arabidopsis.blastp.tsv"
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


def ncbi_metadata() -> dict[str, dict[str, str]]:
    output = {}
    for species, accession in NCBI_ASSEMBLIES.items():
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


def parse_ncbi_candidates() -> list[dict[str, object]]:
    records = []
    species_map = {
        "Nicotiana tabacum": "Nicotiana tabacum",
        "Cornus florida": "Cornus florida",
        "Fragaria vesca subsp. vesca": "Fragaria vesca",
    }
    with (DATA / "batch_a_candidate_records.gp").open() as handle:
        for record in SeqIO.parse(handle, "genbank"):
            organism = record.annotations.get("organism", "")
            if organism not in species_map:
                continue
            cds = next(feature for feature in record.features if feature.type == "CDS")
            source = next((feature for feature in record.features if feature.type == "source"), None)
            q = cds.qualifiers
            gene = q.get("gene", [""])[0]
            locus_tag = q.get("locus_tag", [""])[0]
            gene_id = next(
                (x.split(":", 1)[1] for x in q.get("db_xref", []) if x.startswith("GeneID:")),
                "",
            )
            coded_by = q.get("coded_by", [""])[0]
            match = re.search(r"(?:complement\()?([NX][MR]_\d+\.\d+)", coded_by)
            transcript = match.group(1) if match else ""
            chromosome = ""
            if source:
                chromosome = source.qualifiers.get("chromosome", [""])[0]
            records.append(
                {
                    "species": species_map[organism],
                    "protein": record.id,
                    "protein_length_aa": len(record.seq),
                    "description": record.description,
                    "gene_symbol": gene,
                    "locus_id": locus_tag or gene,
                    "ncbi_gene_id": gene_id,
                    "transcript": transcript,
                    "chromosome": chromosome,
                }
            )
    return records


def parse_pine_candidates() -> list[dict[str, object]]:
    wanted = {
        "PITA_02079": 519,
        "PITA_21143": 189,
        "PITA_49251": 516,
    }
    return [
        {
            "species": "Pinus taeda",
            "protein": protein,
            "protein_length_aa": length,
            "description": "TreeGenes Pita v2.01 predicted protein; no functional label in FASTA header",
            "gene_symbol": "",
            "locus_id": protein,
            "ncbi_gene_id": "",
            "transcript": "",
            "chromosome": "",
        }
        for protein, length in wanted.items()
    ]


def main() -> None:
    with (ROOT / "genes_table.csv").open(newline="") as handle:
        reader = csv.DictReader(handle)
        old_rows = [row for row in reader if row["species"] in ORIGINAL_SPECIES]
        old_columns = list(reader.fieldnames or [])
    if len(old_rows) != 9:
        raise RuntimeError(f"Expected 9 original S1 rows, found {len(old_rows)}")

    metadata = ncbi_metadata()
    metadata["Pinus taeda"] = {
        "assembly_accession": PINE_ASSEMBLY,
        "assembly_name": "Ptaeda2.0 assembly with TreeGenes Pita v2.01 annotation",
        "assembly_level": "Scaffold",
        "annotation_name": "TreeGenes Pita v2.01",
        "annotation_release_date": "",
        "assembly_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{PINE_ASSEMBLY}/",
        "source_database": "TreeGenes peptide annotation",
    }
    keys = {**NCBI_ASSEMBLIES, "Pinus taeda": PINE_KEY}
    strict = {
        species: {
            pfam: strict_hits(key, pfam)
            for pfam in ("PF01488", "PF08501")
        }
        for species, key in keys.items()
    }
    pf14 = permissive_domains("PF01488")
    pf85 = permissive_domains("PF08501")
    blast = blast_results()
    records = parse_ncbi_candidates() + parse_pine_candidates()

    grouped: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for record in records:
        grouped[(str(record["species"]), str(record["locus_id"]), str(record["ncbi_gene_id"]))].append(record)

    new_rows = []
    for (species, locus, gene_id), isoforms in sorted(grouped.items()):
        strict_both = [
            record for record in isoforms
            if record["protein"] in strict[species]["PF01488"]
            and record["protein"] in strict[species]["PF08501"]
        ]
        included = bool(strict_both)
        pool = strict_both if strict_both else isoforms
        representative = max(
            pool,
            key=lambda record: (int(record["protein_length_aa"]), str(record["protein"])),
        )
        protein = str(representative["protein"])
        reason = (
            "Included: at least one isoform passes Pfam gathering thresholds for both PF01488 "
            "and PF08501; BLASTP to Arabidopsis SDH supports homology."
            if included else
            "Excluded from target set: no isoform passes both pre-registered Pfam gathering "
            "thresholds; retained as a reported borderline or truncated candidate."
        )
        gene_url = f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}" if gene_id else ""
        protein_url = (
            f"https://www.ncbi.nlm.nih.gov/protein/{protein}"
            if gene_id else PINE_FASTA_URL
        )
        homeolog_status = (
            "unresolved: allotetraploid locus; parental-subgenome assignment is not established by the protein package"
            if species == "Nicotiana tabacum" else "not applicable"
        )
        absent_domain = {
            "full_evalue": "", "full_score": "",
            "domain_ievalue": "", "domain_score": "",
        }
        p14 = pf14.get(protein, absent_domain)
        p85 = pf85.get(protein, absent_domain)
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
            "homeolog_status": homeolog_status,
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
            "gene_url": gene_url,
            "protein_url": protein_url,
            "pf01488_url": "https://www.ebi.ac.uk/interpro/entry/pfam/PF01488/",
            "pf08501_url": "https://www.ebi.ac.uk/interpro/entry/pfam/PF08501/",
        }
        new_rows.append(row)

    counts = defaultdict(int)
    for row in new_rows:
        if row["target_status"] == "included":
            counts[row["species"]] += 1
    for row in new_rows:
        row["included_sdh_loci_in_species"] = counts[row["species"]]
        row["paralog_status"] = (
            "single identified target locus"
            if counts[row["species"]] == 1 else "member of multi-locus SDH candidate family"
        ) if row["target_status"] == "included" else "excluded candidate"

    extra_columns = ["chromosome", "homeolog_status", "source_database"]
    columns = old_columns + [column for column in extra_columns if column not in old_columns]
    for row in old_rows:
        row.setdefault("chromosome", "")
        row.setdefault("homeolog_status", "not applicable")
        row.setdefault("source_database", "NCBI RefSeq protein annotation")
    for row in new_rows:
        for column in columns:
            row.setdefault(column, "")
    with (ROOT / "genes_table.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(old_rows + new_rows)


if __name__ == "__main__":
    main()
