# LocusLens

**Interactive regulatory genomics & variant exploration workbench** powered by **AlphaGenome 2**, **Ensembl**, **ENCODE SCREEN**, **GTEx v10**, **gnomAD v4**, **ClinVar**, **dbSNP**, **UCSC phyloP100way**, and **JASPAR 2024**.

> **Research Use Only:** LocusLens and AlphaGenome outputs are strictly for **non-commercial molecular and functional research** ([AlphaGenome Terms](https://alphagenome.google/terms)). Nothing here constitutes medical advice, clinical diagnosis, or clinical risk assessment.

---

## Why LocusLens?

Most computational genomics demos are static notebooks—and API-gated tools break when a reviewer lacks an API key. **LocusLens** uses a **Hybrid Showcase + Live Analysis** architecture:

1. **Zero-Setup Interactive Showcase (GitHub Pages):** Immediately explore **4 real, curated GRCh38 benchmark loci** built with live public genomics data (zero fabricated scores):
   - **`HBB` (`chr11`)** — β-globin promoter CACCC/KLF1 regulatory variant (`rs33944208`) + sickle-cell benchmark (`rs334`, where AlphaMissense scores `0.223 likely_benign` despite severe polymerization effects).
   - **`BCL11A` (`chr2`)** — Iconic `+62` erythroid enhancer fetal-hemoglobin QTL (`rs1427407`) inside an ultra-constrained TF gene (`LOEUF = 0.11`).
   - **`CAPN3` (`chr15`)** — 24-exon skeletal muscle locus highlighting paired splicing-junction + continuous `RNA_SEQ` evaluation (`chr15:42387805:C>G`, `AlphaMissense = 0.928`).
   - **`PCSK9` (`chr1`)** — Cardiovascular drug target showcasing loss-of-function tolerance (`LOEUF = 1.14`), protective `R46L` (`rs11591147`), and upstream regulatory variant `rs11206510`.
2. **Dynamic Analysis in the Browser & Backend:**
   - **Interactive SVG Genome Browser:** Drag to pan, zoom to base-pair resolution, hover ENCODE cCREs for experimental Z-scores (`DNase`, `ATAC`, `H3K4me3`, `H3K27ac`, `CTCF`), inspect strand-aware MANE Select exons/CDS/UTR, and align real UCSC `phyloP100way` conservation tracks.
   - **Real-Time DNA Mutator & JASPAR PWM Scanner:** Click any nucleotide in the real GRCh38 regulatory window, swap `A/C/G/T`, and immediately compute **both-strand `ΔPWM` log-odds** to detect TF motif **disruption** vs. ***de novo* creation** (`GATA1`, `KLF1`, `CTCF`, `HNF4A`).
   - **Variant Query & VCF Upload:** Paste any 1-based GRCh38 `chr:pos:ref>alt` variant or load a `.vcf` file to jump straight to analysis, verify the reference allele via Ensembl REST (live backend), run **AlphaGenome 2 + Atlas AVI** scoring, and generate **exact AlphaGenome Atlas deep links** (including mandatory `RNA_SEQ` co-plotting alongside splicing modalities).
   - **One-Click Report Export:** Export clean Markdown molecular variant reports with full provenance and deep links.

---

## Architecture

```mermaid
flowchart LR
    U[Browser / Recruiter] --> FE[React + TypeScript + Vite<br/>Interactive SVG Tracks & PWM Scanner]
    FE -->|Static Demo Mode| JSON[Curated Real Public Data<br/>frontend/public/data/*.json]
    FE -->|Live Mode /api/*| BE[FastAPI Backend<br/>backend/app]
    BE --> AG[AlphaGenome 2 SDK<br/>& Atlas AVI]
    BE --> ENS[Ensembl REST<br/>GRCh38 REF Verification]
    FE -->|Deep Links| ATLAS[AlphaGenome Atlas Web UI]
    CUR[scripts/curate_alphagenome.py] -->|Enrich w/ API Key| JSON
```

---

## Quick Start

### 1. Frontend (Static Showcase — no API key required)
```bash
cd frontend
npm install
npm run dev
# Opens http://localhost:5173
```

### 2. Backend (Live Ensembl REF verification + optional AlphaGenome 2)
```bash
cd backend
uv sync --extra dev
uv run uvicorn app.main:app --reload --port 8000
```

### Enabling live AlphaGenome 2 + Atlas AVI scoring

Register for a non-commercial key at [alphagenome.google/api](https://alphagenome.google/api).

**1. Put the key in `~/.env`** — your home folder, *not* the project folder.
The repo's `.gitignore` excludes `.env`, and the key is never sent to the
browser.

```bash
# macOS / Linux
echo 'ALPHAGENOME_API_KEY=your_key_here' >> ~/.env

# Windows PowerShell
Add-Content $HOME\.env 'ALPHAGENOME_API_KEY=your_key_here'
```

**2. Confirm which scorers your key is served.** Scorer names are set by the
service, not by this repo, so check them before a full run:

```bash
uv sync --extra alphagenome --extra dev
uv run ../scripts/curate_alphagenome.py --list-scorers
```

If a scorer reports `returned NOTHING`, update `AVI_SCORER` /
`AVI_FEATURE_SCORER` in `backend/app/services/atlas_parsing.py` to the names
shown.

**3. Populate the loci.** Start with one to check the output:

```bash
uv run ../scripts/curate_alphagenome.py --loci HBB
uv run ../scripts/curate_alphagenome.py --loci HBB BCL11A CAPN3 PCSK9
```

The script prints a per-locus summary and exits with status `2` if nothing
was populated, so an empty run cannot pass unnoticed. Individual variant
failures are recorded against that variant and do not abort the run.

### 3. Docker (Single Container)
```bash
docker build -t locuslens .
docker run -p 8000:8000 -e ALPHAGENOME_API_KEY="$ALPHAGENOME_API_KEY" locuslens
```

---

## Running Tests

```bash
cd backend && uv run ruff check app tests && uv run pytest -v
cd ../frontend && npm run build
```

GitHub Actions automatically runs backend linting/tests, TypeScript checking, Vite builds, and deploys the interactive showcase to **GitHub Pages** on pushes to `main`.

---

## Data Sources & Terms

All baseline locus fixtures in `frontend/public/data/` and `backend/app/data/` were compiled reproducibly via `scripts/build_showcase_data.py` from real public APIs:
- **Ensembl REST API** (GRCh38 gene structures, MANE Select, DNA sequences, VEP + AlphaMissense)
- **ENCODE SCREEN** (Registry of candidate *cis*-Regulatory Elements, cCRE Z-scores)
- **GTEx v10** (Median tissue expression TPM)
- **gnomAD v4** (Gene constraint `pLI`/`LOEUF` and population allele frequencies)
- **ClinVar & dbSNP** (Benchmark variant classifications and GRCh38 SPDI coordinates)
- **UCSC Genome Browser** (`phyloP100way` / `phastCons100way` vertebrate conservation)
- **JASPAR 2024** (`GATA1`, `KLF1`, `CTCF`, `HNF4A` PFMs/PWMs)
- **AlphaGenome 2 & Atlas** (Live SDK client + Atlas deep links; requires `ALPHAGENOME_API_KEY` for precomputed score enrichment)

License terms notices are recorded under `.licenses/`. Source code is released under the [MIT License](LICENSE).
