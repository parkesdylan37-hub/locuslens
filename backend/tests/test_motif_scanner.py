import pytest

from app.services.motif_scanner import reverse_complement, scan_variant_motifs
from app.services.showcase_store import get_motifs


def test_reverse_complement():
    assert reverse_complement("GATA") == "TATC"
    assert reverse_complement("ACGTN") == "NACGT"


def test_gata1_motif_disruption_detected():
    motifs = get_motifs()
    assert "MA0035.5" in motifs
    # Embed consensus CTATCTC (reverse complement of GAGATAG) inside a dummy window
    seq = "GGGGGCTATCTCGGGGGG"
    result = scan_variant_motifs(
        sequence=seq,
        seq_start=100,
        mut_pos=108,  # A inside CTATCTC -> G should strongly disrupt GATA1
        alt_base="G",
        motifs=motifs,
        motif_ids=["MA0035.5"],
    )
    hit = result["motifs"][0]
    assert hit["matrix_id"] == "MA0035.5"
    assert hit["delta_score"] < -1.0
    assert hit["effect"] == "disrupted"


def test_out_of_bounds_position_raises():
    with pytest.raises(ValueError):
        scan_variant_motifs("ACGTACGTACGTACGT", 100, 999, "A", get_motifs())
