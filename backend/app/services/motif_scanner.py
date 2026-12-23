"""Pure-Python JASPAR PWM scanner computing REF vs ALT log-odds deltas."""
from __future__ import annotations

from typing import Any

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq: str) -> str:
    return seq.upper().translate(_COMPLEMENT)[::-1]


def _score_kmer(kmer: str, pwm: dict[str, list[float]]) -> float:
    score = 0.0
    for idx, base in enumerate(kmer):
        col = pwm.get(base)
        if col is None or idx >= len(col):
            continue
        score += float(col[idx])
    return score


def scan_variant_motifs(
    sequence: str,
    seq_start: int,
    mut_pos: int,
    alt_base: str,
    motifs: dict[str, dict[str, Any]],
    motif_ids: list[str] | None = None,
) -> dict[str, Any]:
    """Scan both DNA strands across windows overlapping a single-base substitution."""
    seq = sequence.upper()
    offset = mut_pos - seq_start
    if offset < 0 or offset >= len(seq):
        raise ValueError(f"mut_pos {mut_pos} is outside sequence window [{seq_start}, {seq_start + len(seq) - 1}]")

    ref_base = seq[offset]
    alt_base = alt_base.upper()
    alt_seq = seq[:offset] + alt_base + seq[offset + 1 :]

    selected = motif_ids or list(motifs.keys())
    hits: list[dict[str, Any]] = []

    for mid in selected:
        motif = motifs.get(mid)
        if not motif:
            continue
        pwm = motif["pwm"]
        w = int(motif["length"])
        best_hit: dict[str, Any] | None = None

        lo = max(0, offset - w + 1)
        hi = min(len(seq) - w, offset)
        for start_idx in range(lo, hi + 1):
            ref_k = seq[start_idx : start_idx + w]
            alt_k = alt_seq[start_idx : start_idx + w]
            for strand, rk, ak in (
                ("+", ref_k, alt_k),
                ("-", reverse_complement(ref_k), reverse_complement(alt_k)),
            ):
                ref_score = _score_kmer(rk, pwm)
                alt_score = _score_kmer(ak, pwm)
                delta = alt_score - ref_score
                if best_hit is None or abs(delta) > abs(best_hit["delta_score"]):
                    best_hit = {
                        "matrix_id": motif["matrix_id"],
                        "name": motif["name"],
                        "consensus": motif["consensus"],
                        "strand": strand,
                        "window_start": seq_start + start_idx,
                        "window_end": seq_start + start_idx + w - 1,
                        "ref_kmer": rk,
                        "alt_kmer": ak,
                        "ref_score": round(ref_score, 3),
                        "alt_score": round(alt_score, 3),
                        "delta_score": round(delta, 3),
                        "effect": (
                            "disrupted"
                            if delta <= -1.0
                            else "created_or_enhanced"
                            if delta >= 1.0
                            else "neutral"
                        ),
                    }
        if best_hit:
            hits.append(best_hit)

    hits.sort(key=lambda h: abs(h["delta_score"]), reverse=True)
    return {
        "position": mut_pos,
        "ref_base": ref_base,
        "alt_base": alt_base,
        "motifs": hits,
    }
