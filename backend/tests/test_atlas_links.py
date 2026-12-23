from urllib.parse import parse_qs, urlparse

from app.services.atlas_links import (
    build_locus_atlas_url,
    build_track_predictions_url,
    build_variant_atlas_url,
)


def test_variant_atlas_url_includes_rna_and_dnase_with_tf():
    url = build_variant_atlas_url(
        "chr2:60490908:T>G",
        biosample="K562",
        modalities=["RNA_SEQ", "DNASE", "CHIP_TF"],
        focus_tf="GATA1",
    )
    qs = parse_qs(urlparse(url).query)
    assert qs["q"] == ["chr2:60490908:T>G"]
    assert qs["m"] == ["variant"]
    filters = qs["f"][0]
    assert "BIOSAMPLE_NAME:K562" in filters
    assert "SCORER_MODALITY:RNA-seq" in filters
    assert "SCORER_MODALITY:DNase" in filters
    assert "ASSAY_TRANSCRIPTOR_FACTOR:GATA1" in filters
    assert "avi" in qs["lItems"][0]


def test_splicing_automatically_coplots_rna_seq():
    url = build_variant_atlas_url(
        "chr15:42387805:C>G",
        biosample="Muscle_Skeletal",
        modalities=["SPLICE_JUNCTIONS"],
    )
    qs = parse_qs(urlparse(url).query)
    assert "SCORER_MODALITY:RNA-seq" in qs["f"][0]
    assert "section:RNA_SEQ" in qs["lItems"][0]
    assert "section:SPLICE_JUNCTIONS" in qs["lItems"][0]


def test_locus_and_track_predictions_urls():
    locus_url = build_locus_atlas_url("chr11:5224800-5228200", biosample="K562")
    assert "m=locus" in locus_url
    pred_url = build_track_predictions_url(
        "chr15:42387805:C>G",
        interval="chr15:42358500-42413500",
        active_modality="SPLICE_JUNCTIONS",
    )
    qs = parse_qs(urlparse(pred_url).query)
    assert qs["i"] == ["chr15:42358500-42413500"]
    assert qs["md"] == ["SPLICE_JUNCTIONS"]
