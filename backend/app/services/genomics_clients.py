"""Lightweight async REST clients for live public genomics annotations."""
from __future__ import annotations

from typing import Any

import httpx

ENSEMBL_REST = "https://rest.ensembl.org"
TIMEOUT = httpx.Timeout(12.0)


async def fetch_ensembl_ref_check(variant_str: str) -> dict[str, Any]:
    """Fetch reference base from Ensembl GRCh38 to verify VCF REF allele."""
    chrom, pos_s, alleles = variant_str.split(":")
    chrom_bare = chrom.removeprefix("chr")
    pos = int(pos_s)
    ref, alt = alleles.upper().split(">", 1)
    start = max(1, pos - 25)
    end = pos + len(ref) - 1 + 25
    url = f"{ENSEMBL_REST}/sequence/region/human/{chrom_bare}:{start}..{end}:1"
    async with httpx.AsyncClient(timeout=TIMEOUT) as client:
        resp = await client.get(url, headers={"Accept": "text/plain"})
        resp.raise_for_status()
        seq = resp.text.strip().upper()
    ref_offset = pos - start
    observed = seq[ref_offset : ref_offset + len(ref)]
    return {
        "variant": variant_str,
        "chrom": chrom,
        "pos": pos,
        "expected_ref": ref,
        "observed_ref": observed,
        "ref_match": observed == ref,
        "alt": alt,
        "context_start": start,
        "context_sequence": seq,
    }


async def fetch_ensembl_gene_lookup(symbol: str) -> dict[str, Any]:
    """Resolve a human gene symbol via Ensembl GRCh38 REST API."""
    url = f"{ENSEMBL_REST}/lookup/symbol/homo_sapiens/{symbol.upper()}?expand=1"
    async with httpx.AsyncClient(timeout=TIMEOUT) as client:
        resp = await client.get(url, headers={"Accept": "application/json"})
        resp.raise_for_status()
        data = resp.json()
    return {
        "gene_id": data.get("id"),
        "symbol": data.get("display_name"),
        "description": data.get("description"),
        "chromosome": f"chr{data.get('seq_region_name')}",
        "start": data.get("start"),
        "end": data.get("end"),
        "strand": "+" if int(data.get("strand", 1)) >= 0 else "-",
        "biotype": data.get("biotype"),
    }
