from fastapi.testclient import TestClient

from app.main import app

client = TestClient(app)


def test_health_endpoint():
    resp = client.get("/api/health")
    assert resp.status_code == 200
    body = resp.json()
    assert body["status"] == "ok"
    assert "HBB" in body["showcase_loci"]
    assert body["research_use_only"] is True


def test_loci_and_hbb_fixture():
    resp = client.get("/api/loci")
    assert resp.status_code == 200
    assert len(resp.json()["loci"]) == 4

    hbb = client.get("/api/loci/HBB")
    assert hbb.status_code == 200
    doc = hbb.json()
    assert doc["symbol"] == "HBB"
    assert len(doc["structure"]["exons"]) == 3
    assert len(doc["sequence_window"]["sequence"]) == len(doc["sequence_window"]["conservation"])


def test_unknown_locus_returns_404():
    assert client.get("/api/loci/NOTAGENE999").status_code == 404


def test_analyze_variant_validation():
    bad = client.post("/api/analyze/variant", json={"variant": "rs1427407"})
    assert bad.status_code == 422


def test_motif_scan_endpoint():
    resp = client.post(
        "/api/motifs/scan",
        json={
            "sequence": "GGGGGCTATCTCGGGGGG",
            "seq_start": 100,
            "mut_pos": 108,
            "alt_base": "G",
            "motif_ids": ["MA0035.5"],
        },
    )
    assert resp.status_code == 200
    assert resp.json()["motifs"][0]["delta_score"] < 0
