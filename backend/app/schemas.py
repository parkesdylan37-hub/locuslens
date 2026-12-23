"""Pydantic request and response schemas for LocusLens API."""
from __future__ import annotations

from typing import Any

from pydantic import BaseModel, Field, field_validator


class VariantQuery(BaseModel):
    variant: str = Field(..., description="1-based GRCh38 variant in chr:pos:ref>alt format")
    biosample: str = Field(default="K562", description="Target cell line or GTEx tissue name")
    condition_curie: str | None = Field(
        default=None,
        description="Optional AlphaGenome 2 UBERON/CL condition CURIE",
    )
    gene: str | None = Field(default=None, description="Optional gene symbol for Atlas bounds")
    modalities: list[str] = Field(
        default_factory=lambda: ["RNA_SEQ", "DNASE", "CHIP_TF"],
        description="Modalities to score or link",
    )
    focus_tf: str | None = Field(default=None, description="Optional transcription factor for ChIP-TF")

    @field_validator("variant")
    @classmethod
    def validate_variant_format(cls, v: str) -> str:
        s = v.strip()
        if ":" not in s or ">" not in s:
            raise ValueError("Variant must use 1-based GRCh38 format: chr:pos:ref>alt")
        parts = s.split(":")
        if len(parts) != 3:
            raise ValueError("Variant must have 3 colon-separated parts: chr:pos:ref>alt")
        chrom, pos_str, alleles = parts
        if not chrom.startswith("chr"):
            chrom = f"chr{chrom}"
        if not pos_str.isdigit() or int(pos_str) < 1:
            raise ValueError("Position must be a positive 1-based integer")
        ref, alt = alleles.upper().split(">", 1)
        if not ref or not alt or any(b not in "ACGTN" for b in ref + alt):
            raise ValueError("Ref and alt alleles must contain valid IUPAC bases (ACGTN)")
        return f"{chrom}:{int(pos_str)}:{ref}>{alt}"


class MotifScanRequest(BaseModel):
    sequence: str = Field(..., min_length=15, max_length=5000)
    seq_start: int = Field(..., ge=1, description="1-based genomic start coordinate of sequence")
    mut_pos: int = Field(..., ge=1, description="1-based genomic coordinate of single-base substitution")
    alt_base: str = Field(..., min_length=1, max_length=1)
    motif_ids: list[str] | None = None

    @field_validator("alt_base")
    @classmethod
    def validate_alt(cls, v: str) -> str:
        b = v.upper()
        if b not in {"A", "C", "G", "T"}:
            raise ValueError("alt_base must be one of A, C, G, T")
        return b


class HealthResponse(BaseModel):
    status: str
    alphagenome_key_configured: bool
    alphagenome_sdk_installed: bool
    assembly: str = "GRCh38"
    showcase_loci: list[str]
    research_use_only: bool = True
    extra: dict[str, Any] = Field(default_factory=dict)
