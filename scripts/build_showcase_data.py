#!/usr/bin/env python3
"""Compile real public genomics exports into compact LocusLens showcase JSONs.

Reads raw outputs fetched by the official genomics plugin wrappers (Ensembl,
ClinVar, dbSNP, gnomAD, ENCODE SCREEN, GTEx, UCSC conservation, and JASPAR)
and writes clean JSON fixtures consumed by both the static GitHub Pages
frontend and the FastAPI backend.
"""
from __future__ import annotations

import json
import math
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

RAW_DIR = Path("/tmp/ll_raw")
ROOT = Path(__file__).resolve().parent.parent
FRONTEND_DATA = ROOT / "frontend" / "public" / "data"
BACKEND_DATA = ROOT / "backend" / "app" / "data"


def load_json(path: Path) -> Any:
    if not path.exists():
        return None
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def parse_jaspar_motif(path: Path) -> dict[str, Any]:
    text = path.read_text(encoding="utf-8")
    matrix_id = re.search(r"Matrix ID:\s*(\S+)", text)
    name = re.search(r"Name:\s*(\S+)", text)
    pfm: dict[str, list[float]] = {}
    for base in ("A", "C", "G", "T"):
        m = re.search(rf"^{base}\s*\[\s*([^\]]+)\]", text, re.MULTILINE)
        if m:
            pfm[base] = [float(x) for x in m.group(1).split()]
    length = len(pfm.get("A", []))
    pwm: dict[str, list[float]] = {b: [] for b in ("A", "C", "G", "T")}
    consensus = []
    info_content = []
    pseudocount = 0.8
    for i in range(length):
        col = {b: pfm[b][i] for b in ("A", "C", "G", "T")}
        total = sum(col.values()) + pseudocount
        best_base = max(col, key=lambda b: col[b])
        consensus.append(best_base)
        ic = 2.0
        for b in ("A", "C", "G", "T"):
            p = (col[b] + pseudocount / 4.0) / total
            pwm[b].append(round(math.log2(p / 0.25), 4))
            if p > 0:
                ic += p * math.log2(p)
        info_content.append(round(max(0.0, ic), 3))
    return {
        "matrix_id": matrix_id.group(1) if matrix_id else path.stem,
        "name": name.group(1) if name else path.stem,
        "length": length,
        "consensus": "".join(consensus),
        "pfm": pfm,
        "pwm": pwm,
        "information_content": info_content,
    }


def extract_phylop(path: Path, key: str) -> list[dict[str, float | int]]:
    raw = load_json(path)
    if not raw or not isinstance(raw, dict):
        return []
    first_key = next(iter(raw.keys()), None)
    if not first_key:
        return []
    items = raw[first_key].get("tracks", {}).get("phyloP100way", [])
    phast_items = raw[first_key].get("tracks", {}).get("phastCons100way", [])
    phast_map = {it["start"] + 1: it["value"] for it in phast_items}
    out = []
    for it in items:
        pos = int(it["start"]) + 1
        out.append(
            {
                "pos": pos,
                "phylop": round(float(it["value"]), 3),
                "phastcons": round(float(phast_map.get(pos, 0.0)), 3),
            }
        )
    return out


def extract_ccres(paths: list[Path], max_items: int = 120) -> list[dict[str, Any]]:
    seen = set()
    rows = []
    for path in paths:
        raw = load_json(path)
        if not raw:
            continue
        items = raw.get("data", {}).get("getcCREZScoresQuery", [])
        for it in items:
            acc = it.get("accession")
            if acc in seen:
                continue
            seen.add(acc)
            rows.append(
                {
                    "accession": acc,
                    "group": it.get("ccre_group", "Unknown"),
                    "chromosome": it.get("chromosome"),
                    "start": int(it.get("start", 0)),
                    "end": int(it.get("stop", 0)),
                    "dnase_z": round(float(it.get("dnase_max_zscore") or 0.0), 2),
                    "atac_z": round(float(it.get("atac_max_zscore") or 0.0), 2),
                    "h3k4me3_z": round(float(it.get("h3k4me3_max_zscore") or 0.0), 2),
                    "h3k27ac_z": round(float(it.get("h3k27ac_max_zscore") or 0.0), 2),
                    "ctcf_z": round(float(it.get("ctcf_max_zscore") or 0.0), 2),
                }
            )
    rows.sort(key=lambda r: (r["start"], r["end"]))
    return rows[:max_items]


def extract_structure(symbol: str) -> dict[str, Any]:
    raw = load_json(RAW_DIR / f"{symbol}_structure.json") or {}
    exons = sorted(
        [
            {
                "id": e.get("id"),
                "start": int(e["start"]),
                "end": int(e["end"]),
                "length": int(e["end"]) - int(e["start"]) + 1,
            }
            for e in raw.get("Exon", [])
        ],
        key=lambda e: e["start"],
    )
    strand = "+" if int(raw.get("strand", 1)) >= 0 else "-"
    if strand == "-":
        for idx, ex in enumerate(reversed(exons), start=1):
            ex["exon_number"] = idx
    else:
        for idx, ex in enumerate(exons, start=1):
            ex["exon_number"] = idx

    translation = raw.get("Translation") or {}
    cds_start = int(translation["start"]) if translation.get("start") else None
    cds_end = int(translation["end"]) if translation.get("end") else None
    return {
        "transcript_id": raw.get("id"),
        "display_name": raw.get("display_name"),
        "biotype": raw.get("biotype"),
        "chromosome": f"chr{raw.get('seq_region_name')}",
        "start": int(raw.get("start", 0)),
        "end": int(raw.get("end", 0)),
        "strand": strand,
        "protein_id": translation.get("id"),
        "protein_length": int(translation.get("length", 0)) if translation.get("length") else None,
        "cds_start": cds_start,
        "cds_end": cds_end,
        "exons": exons,
    }


def extract_gnomad_freq(rsid: str) -> dict[str, Any] | None:
    raw = load_json(RAW_DIR / f"gn_{rsid}.json")
    if not raw:
        return None
    var = (raw.get("data") or {}).get("variant")
    if not var:
        return None
    genome = var.get("genome") or {}
    exome = var.get("exome") or {}
    source = genome if genome.get("an") else exome
    if not source:
        return None
    pops = []
    for p in source.get("populations", []):
        pid = p.get("id", "")
        if pid in {"afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"} and p.get("an"):
            pops.append(
                {
                    "population": pid.upper(),
                    "ac": p.get("ac", 0),
                    "an": p.get("an", 0),
                    "af": round(float(p.get("ac", 0)) / float(p["an"]), 6),
                }
            )
    pops.sort(key=lambda x: x["af"], reverse=True)
    return {
        "variant_id": var.get("variant_id"),
        "dataset": "genome" if genome.get("an") else "exome",
        "ac": source.get("ac"),
        "an": source.get("an"),
        "af": source.get("af"),
        "homozygotes": source.get("homozygote_count"),
        "popmax_faf95": (source.get("faf95") or {}).get("popmax"),
        "popmax_population": ((source.get("faf95") or {}).get("popmax_population") or "").upper() or None,
        "populations": pops,
    }


def extract_vep_summary(path: Path, target_transcript: str | None = None, target_alt: str | None = None) -> dict[str, Any] | None:
    raw = load_json(path)
    if not raw:
        return None
    record = raw[0] if isinstance(raw, list) and raw else raw
    tcs = record.get("transcript_consequences") or []
    chosen = None
    for tc in tcs:
        if target_transcript and tc.get("transcript_id") == target_transcript:
            if not target_alt or tc.get("variant_allele") == target_alt:
                chosen = tc
                break
    if not chosen:
        for tc in tcs:
            if tc.get("canonical") == 1 and (not target_alt or tc.get("variant_allele") == target_alt):
                chosen = tc
                break
    if not chosen and tcs:
        chosen = tcs[0]
    if not chosen:
        return None
    am = chosen.get("alphamissense") or {}
    return {
        "most_severe_consequence": record.get("most_severe_consequence"),
        "transcript_id": chosen.get("transcript_id"),
        "consequence_terms": chosen.get("consequence_terms") or [],
        "amino_acids": chosen.get("amino_acids"),
        "codons": chosen.get("codons"),
        "sift_prediction": chosen.get("sift_prediction"),
        "sift_score": chosen.get("sift_score"),
        "polyphen_prediction": chosen.get("polyphen_prediction"),
        "polyphen_score": chosen.get("polyphen_score"),
        "alphamissense_class": am.get("am_class"),
        "alphamissense_score": am.get("am_pathogenicity"),
        "conservation": chosen.get("conservation"),
        "loeuf": chosen.get("lof_oe_ci_upper") or chosen.get("loftool"),
        "haplo_score": chosen.get("dosage_sensitivity_haplo") or chosen.get("pHaplo"),
        "triplo_score": chosen.get("dosage_sensitivity_triplo") or chosen.get("pTriplo"),
    }


def extract_vep_fields_safe(path: Path, target_transcript: str | None = None, target_alt: str | None = None) -> dict[str, Any] | None:
    raw = load_json(path)
    if not raw:
        return None
    record = raw[0] if isinstance(raw, list) and raw else raw
    tcs = record.get("transcript_consequences") or []
    candidates = [tc for tc in tcs if not target_alt or tc.get("variant_allele") == target_alt]
    chosen = next((tc for tc in candidates if tc.get("transcript_id") == target_transcript), None)
    if not chosen:
        chosen = next((tc for tc in candidates if tc.get("mane_select") or tc.get("canonical")), None)
    if not chosen and candidates:
        chosen = candidates[0]
    if not chosen:
        return None
    am = chosen.get("alphamissense") or {}
    ds = chosen.get("dosage_sensitivity") or {}
    return {
        "most_severe_consequence": record.get("most_severe_consequence"),
        "transcript_id": chosen.get("transcript_id"),
        "gene_symbol": chosen.get("gene_symbol"),
        "consequence_terms": chosen.get("consequence_terms") or [],
        "amino_acids": chosen.get("amino_acids"),
        "sift_prediction": chosen.get("sift_prediction"),
        "sift_score": chosen.get("sift_score"),
        "polyphen_prediction": chosen.get("polyphen_prediction"),
        "polyphen_score": chosen.get("polyphen_score"),
        "alphamissense_class": am.get("am_class"),
        "alphamissense_score": am.get("am_pathogenicity"),
        "conservation": chosen.get("conservation"),
        "dosage_haplo": ds.get("phaplo") if isinstance(ds, dict) else chosen.get("phaplo"),
        "dosage_triplo": ds.get("ptriplo") if isinstance(ds, dict) else chosen.get("ptriplo"),
        "loeuf": chosen.get("loeuf"),
    }


def load_seq(path: Path) -> str:
    return re.sub(r"\s+", "", path.read_text(encoding="utf-8")).upper() if path.exists() else ""


LOCUS_CONFIGS = [
    {
        "symbol": "HBB",
        "title": "HBB — β-Globin Promoter & Coding Locus",
        "category": "Hematology & Gene Regulation",
        "tagline": "Classic regulatory & coding benchmark where promoter CACCC/KLF1 mutations alter transcription while Glu6Val (rs334) exemplifies polymerization beyond missense predictors.",
        "default_biosample": "K562",
        "condition_curie": "UBERON:0000178_CL:0000558",
        "window_start": 5224800,
        "window_end": 5228200,
        "seq_window": {"start": 5226900, "end": 5227200, "label": "HBB proximal promoter & exon 1", "file": "HBB_promoter_seq.txt"},
        "phylop_file": "HBB_phylop.json",
        "ccre_files": ["HBB_ccres.json"],
        "featured_variants": [
            {
                "id": "chr11:5227159:G>A",
                "rsid": "rs33944208",
                "label": "HBB -88 C>T (promoter CACCC/KLF1 box)",
                "role": "Regulatory / Promoter",
                "chrom": "chr11",
                "pos": 5227159,
                "ref": "G",
                "alt": "A",
                "clinical_note": "Classic β-thalassemia regulatory variant disrupting a conserved promoter motif.",
                "modalities": ["RNA_SEQ", "DNASE", "CHIP_TF"],
                "focus_tf": "KLF1",
                "gnomad_rsid": None,
                "vep_file": "vep_rs33944208.json",
                "vep_alt": "A",
            },
            {
                "id": "chr11:5227002:T>A",
                "rsid": "rs334",
                "label": "HBB Glu7Val (sickle cell benchmark)",
                "role": "Coding / Missense",
                "chrom": "chr11",
                "pos": 5227002,
                "ref": "T",
                "alt": "A",
                "clinical_note": "AlphaMissense rates it likely_benign (0.2229) because it causes hemoglobin polymerization rather than loss of folding.",
                "modalities": ["RNA_SEQ", "DNASE", "SPLICE_JUNCTIONS"],
                "focus_tf": "GATA1",
                "gnomad_rsid": "rs334",
                "vep_file": "vep_rs334.json",
                "vep_alt": "A",
            },
        ],
        "recommended_motifs": ["MA0493.3", "MA0035.5", "MA0139.2"],
    },
    {
        "symbol": "BCL11A",
        "title": "BCL11A — +62 / +58 Erythroid Enhancer",
        "category": "Enhancer Biology & Gene Editing",
        "tagline": "Flagship non-coding CRISPR therapeutic locus: intronic erythroid enhancers harbor fetal-hemoglobin QTLs in an ultra-constrained transcription factor gene (LOEUF 0.11).",
        "default_biosample": "K562",
        "condition_curie": "UBERON:0000178_CL:0000558",
        "window_start": 60456000,
        "window_end": 60555000,
        "seq_window": {"start": 60490750, "end": 60491060, "label": "BCL11A +62 erythroid enhancer (rs1427407)", "file": "BCL11A_62_seq.txt"},
        "phylop_file": "BCL11A_62_phylop.json",
        "ccre_files": ["BCL11A_ccres.json", "BCL11A_enh_ccres.json", "BCL11A_62_ccres.json"],
        "featured_variants": [
            {
                "id": "chr2:60490908:T>G",
                "rsid": "rs1427407",
                "label": "BCL11A +62 enhancer (HbF GWAS sentinel)",
                "role": "Distal Enhancer",
                "chrom": "chr2",
                "pos": 60490908,
                "ref": "T",
                "alt": "G",
                "clinical_note": "Iconic non-coding variant disrupting erythroid TF occupancy (GATA1/TAL1 composite site) inside intron 2.",
                "modalities": ["RNA_SEQ", "DNASE", "CHIP_TF"],
                "focus_tf": "GATA1",
                "gnomad_rsid": "rs1427407",
                "vep_file": "vep_rs1427407.json",
                "vep_alt": "G",
            },
        ],
        "recommended_motifs": ["MA0035.5", "MA0493.3", "MA0139.2"],
    },
    {
        "symbol": "CAPN3",
        "title": "CAPN3 — Exon 4 Splicing & Expression Locus",
        "category": "Splicing & Transcript Isoforms",
        "tagline": "24-exon skeletal-muscle calpain locus ideal for paired splicing-junction (Sashimi) + continuous RNA-seq inspection under AlphaGenome 2.",
        "default_biosample": "Muscle_Skeletal",
        "condition_curie": "UBERON:0001134",
        "window_start": 42358500,
        "window_end": 42413500,
        "seq_window": {"start": 42387650, "end": 42387950, "label": "CAPN3 exon 4 & flanking splice junctions", "file": "CAPN3_exon4_seq.txt"},
        "phylop_file": "CAPN3_phylop.json",
        "ccre_files": ["CAPN3_ccres.json"],
        "featured_variants": [
            {
                "id": "chr15:42387805:C>G",
                "rsid": None,
                "label": "CAPN3 exon 4 variant (splicing + missense check)",
                "role": "Splicing / Exon 4",
                "chrom": "chr15",
                "pos": 42387805,
                "ref": "C",
                "alt": "G",
                "clinical_note": "Co-examine splice junctions alongside continuous RNA-seq to separate structural splicing effects from transcript abundance.",
                "modalities": ["SPLICE_JUNCTIONS", "RNA_SEQ", "DNASE", "CHIP_TF"],
                "focus_tf": "CTCF",
                "gnomad_rsid": None,
                "vep_file": "vep_capn3_42387805.json",
                "vep_alt": "G",
            },
        ],
        "recommended_motifs": ["MA0139.2", "MA0493.3", "MA0035.5"],
    },
    {
        "symbol": "PCSK9",
        "title": "PCSK9 — Cardiovascular Target & LoF Tolerance",
        "category": "Drug Target Discovery",
        "tagline": "Landmark PCSK9 inhibitor genetics showcase: natural loss-of-function tolerance (LOEUF 1.14) and protective R46L (rs11591147) in liver-expressed biology.",
        "default_biosample": "HepG2",
        "condition_curie": "UBERON:0002107",
        "window_start": 55029000,
        "window_end": 55066000,
        "seq_window": {"start": 55039400, "end": 55039700, "label": "PCSK9 promoter & 5' regulatory region", "file": "PCSK9_promoter_seq.txt"},
        "phylop_file": "PCSK9_phylop.json",
        "ccre_files": ["PCSK9_ccres.json"],
        "featured_variants": [
            {
                "id": "chr1:55039974:G>T",
                "rsid": "rs11591147",
                "label": "PCSK9 R46L (protective LoF benchmark)",
                "role": "Coding / Protective",
                "chrom": "chr1",
                "pos": 55039974,
                "ref": "G",
                "alt": "T",
                "clinical_note": "Famous protective missense allele illustrating why human genetic tolerance informs drug target safety.",
                "modalities": ["RNA_SEQ", "DNASE", "CHIP_TF"],
                "focus_tf": "HNF4A",
                "gnomad_rsid": "rs11591147",
                "vep_file": "vep_rs11591147.json",
                "vep_alt": "T",
            },
            {
                "id": "chr1:55030366:T>C",
                "rsid": "rs11206510",
                "label": "PCSK9 upstream CAD/LDL GWAS tag",
                "role": "Intergenic / Regulatory",
                "chrom": "chr1",
                "pos": 55030366,
                "ref": "T",
                "alt": "C",
                "clinical_note": "Upstream liver-regulatory association ~9 kb from the PCSK9 transcription start site.",
                "modalities": ["RNA_SEQ", "DNASE", "CHIP_TF"],
                "focus_tf": "HNF4A",
                "gnomad_rsid": "rs11206510",
                "vep_file": None,
            },
        ],
        "recommended_motifs": ["MA0114.4", "MA0139.2", "MA0493.3"],
    },
]


def main() -> None:
    FRONTEND_DATA.mkdir(parents=True, exist_ok=True)
    BACKEND_DATA.mkdir(parents=True, exist_ok=True)

    motifs = {}
    for mid in ["MA0035.5", "MA0493.3", "MA0139.2", "MA0114.4"]:
        p = RAW_DIR / f"jaspar_motif_{mid}.json"
        if p.exists():
            motifs[mid] = parse_jaspar_motif(p)

    loci_index = []
    for cfg in LOCUS_CONFIGS:
        sym = cfg["symbol"]
        structure = extract_structure(sym)
        summary = load_json(RAW_DIR / f"{sym}_summary.json") or {}
        constraint = ((load_json(RAW_DIR / f"{sym}_constraint.json") or {}).get("data") or {}).get("gene", {}).get("gnomad_constraint") or {}
        tissues = load_json(RAW_DIR / f"{sym}_tissues.json") or []
        cv_summary = load_json(RAW_DIR / f"{sym}_cv_summary.json") or []
        ccres = extract_ccres([RAW_DIR / f for f in cfg["ccre_files"]])
        seq = load_seq(RAW_DIR / cfg["seq_window"]["file"])
        conservation = extract_phylop(RAW_DIR / cfg["phylop_file"], sym)

        featured = []
        for fv in cfg["featured_variants"]:
            entry = dict(fv)
            entry["gnomad"] = extract_gnomad_freq(fv["gnomad_rsid"]) if fv.get("gnomad_rsid") else None
            entry["vep"] = (
                extract_vep_fields_safe(RAW_DIR / fv["vep_file"], structure.get("transcript_id"), fv.get("vep_alt"))
                if fv.get("vep_file")
                else None
            )
            # Placeholder status explicitly marks live AlphaGenome data as pending API key execution.
            entry["alphagenome"] = {
                "status": "pending_api_key",
                "message": "Run scripts/curate_alphagenome.py with ALPHAGENOME_API_KEY to populate live AlphaGenome 2 scores and 18-modality AVI attributions.",
                "avi_phred": None,
                "avi_raw": None,
                "top_percentile": None,
                "percentile_rank": None,
                "top_modality": None,
                "features": [],
            }
            featured.append(entry)

        locus_doc = {
            "symbol": sym,
            "title": cfg["title"],
            "category": cfg["category"],
            "tagline": cfg["tagline"],
            "assembly": "GRCh38",
            "gene_id": summary.get("id") or structure.get("transcript_id"),
            "description": summary.get("description", ""),
            "default_biosample": cfg["default_biosample"],
            "condition_curie": cfg["condition_curie"],
            "window": {
                "chromosome": structure["chromosome"],
                "start": cfg["window_start"],
                "end": cfg["window_end"],
            },
            "structure": structure,
            "gnomad_constraint": {
                "pli": constraint.get("pli"),
                "oe_lof": constraint.get("oe_lof"),
                "oe_lof_upper": constraint.get("oe_lof_upper"),
                "oe_mis": constraint.get("oe_mis"),
                "oe_mis_upper": constraint.get("oe_mis_upper"),
            },
            "gtex_tissues": [
                {
                    "tissue": t.get("tissueSiteDetailId"),
                    "ontology_id": t.get("ontologyId"),
                    "median_tpm": round(float(t.get("median", 0.0)), 2),
                    "dataset_id": t.get("datasetId"),
                }
                for t in tissues
            ],
            "ccres": ccres,
            "sequence_window": {
                "chromosome": structure["chromosome"],
                "start": cfg["seq_window"]["start"],
                "end": cfg["seq_window"]["end"],
                "label": cfg["seq_window"]["label"],
                "sequence": seq,
                "conservation": conservation,
            },
            "clinvar_variants": [
                {
                    "variant_id": cv.get("variant_id"),
                    "title": cv.get("title"),
                    "clinical_significance": cv.get("clinical_significance"),
                    "review_status": cv.get("review_status"),
                    "last_evaluated": cv.get("last_evaluated"),
                    "variation_type": cv.get("variation_type"),
                    "molecular_consequences": cv.get("molecular_consequences") or [],
                    "phenotypes": cv.get("phenotypes") or [],
                }
                for cv in cv_summary[:15]
            ],
            "featured_variants": featured,
            "recommended_motifs": cfg["recommended_motifs"],
            "provenance": {
                "generated_at": datetime.now(timezone.utc).isoformat(),
                "sources": ["Ensembl REST", "ENCODE SCREEN", "GTEx v10", "gnomAD v4", "ClinVar", "dbSNP", "UCSC phyloP100way", "JASPAR 2024"],
                "alphagenome_populated": False,
                "research_use_only": True,
            },
        }

        out_path = FRONTEND_DATA / f"locus_{sym}.json"
        out_path.write_text(json.dumps(locus_doc, indent=2), encoding="utf-8")
        shutil.copy2(out_path, BACKEND_DATA / f"locus_{sym}.json")
        loci_index.append(
            {
                "symbol": sym,
                "title": cfg["title"],
                "category": cfg["category"],
                "tagline": cfg["tagline"],
                "chromosome": structure["chromosome"],
                "start": cfg["window_start"],
                "end": cfg["window_end"],
                "default_biosample": cfg["default_biosample"],
                "variant_count": len(featured),
                "ccre_count": len(ccres),
                "loeuf": constraint.get("oe_lof_upper"),
                "alphagenome_populated": False,
            }
        )

    motifs_path = FRONTEND_DATA / "motifs.json"
    motifs_path.write_text(json.dumps(motifs, indent=2), encoding="utf-8")
    shutil.copy2(motifs_path, BACKEND_DATA / "motifs.json")

    index_doc = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "assembly": "GRCh38",
        "loci": loci_index,
    }
    index_path = FRONTEND_DATA / "index.json"
    index_path.write_text(json.dumps(index_doc, indent=2), encoding="utf-8")
    shutil.copy2(index_path, BACKEND_DATA / "index.json")

    print(f"Built {len(loci_index)} showcase loci and {len(motifs)} JASPAR motifs -> {FRONTEND_DATA}")


if __name__ == "__main__":
    main()
