import React, { useEffect, useMemo, useRef, useState } from 'react';
import { Compass, ExternalLink, FileUp, Github, Search } from 'lucide-react';
import {
  analyzeVariantDynamic,
  fetchBackendHealth,
  fetchLocus,
  fetchLocusIndex,
  fetchMotifs,
  parseVariantString,
} from './api';
import { AlphaGenomePanel } from './components/AlphaGenomePanel';
import { EvidencePanel } from './components/EvidencePanel';
import { LocusGenomeTrack } from './components/LocusGenomeTrack';
import { ReportModal } from './components/ReportModal';
import { SequenceMotifPanel } from './components/SequenceMotifPanel';
import type {
  BackendHealth,
  DynamicVariantAnalysis,
  FeaturedVariant,
  JasparMotif,
  LocusDocument,
  LocusIndexItem,
} from './types';
import { buildTrackPredictionsUrl, buildVariantAtlasUrl } from './utils/atlasLinks';
import { scanVariantMotifsClient } from './utils/motifScan';
import { buildMarkdownReport } from './utils/report';

const BIOSAMPLES = ['K562', 'Muscle_Skeletal', 'HepG2', 'Whole_Blood'];

export function App() {
  const [index, setIndex] = useState<LocusIndexItem[]>([]);
  const [activeSymbol, setActiveSymbol] = useState<string>('HBB');
  const [locus, setLocus] = useState<LocusDocument | null>(null);
  const [motifs, setMotifs] = useState<Record<string, JasparMotif>>({});
  const [health, setHealth] = useState<BackendHealth | null>(null);

  const [selectedVariant, setSelectedVariant] = useState<FeaturedVariant | null>(null);
  const [selectedPos, setSelectedPos] = useState<number>(5227159);
  const [altBase, setAltBase] = useState<string>('A');

  const [queryInput, setQueryInput] = useState<string>('chr11:5227159:G>A');
  const [biosample, setBiosample] = useState<string>('K562');
  const [queryError, setQueryError] = useState<string | null>(null);
  const [analyzing, setAnalyzing] = useState<boolean>(false);
  const [customAnalysis, setCustomAnalysis] = useState<DynamicVariantAnalysis | null>(null);
  const [customPos, setCustomPos] = useState<number | null>(null);
  const [vcfVariants, setVcfVariants] = useState<string[]>([]);
  const [showReport, setShowReport] = useState<boolean>(false);
  const [loadError, setLoadError] = useState<string | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);

  useEffect(() => {
    Promise.all([fetchLocusIndex(), fetchMotifs(), fetchBackendHealth()])
      .then(([idx, mf, hl]) => {
        setIndex(idx.loci);
        setMotifs(mf);
        setHealth(hl);
      })
      .catch((err) => setLoadError(String(err)));
  }, []);

  useEffect(() => {
    let cancelled = false;
    setLoadError(null);
    fetchLocus(activeSymbol)
      .then((doc) => {
        if (cancelled) return;
        setLocus(doc);
        setBiosample(doc.default_biosample);
        setCustomAnalysis(null);
        setCustomPos(null);
        const firstFv = doc.featured_variants[0] ?? null;
        setSelectedVariant(firstFv);
        if (firstFv && firstFv.pos >= doc.sequence_window.start && firstFv.pos <= doc.sequence_window.end) {
          setSelectedPos(firstFv.pos);
          setAltBase(firstFv.alt);
          setQueryInput(firstFv.id);
        } else {
          const mid = Math.round((doc.sequence_window.start + doc.sequence_window.end) / 2);
          setSelectedPos(mid);
          const off = mid - doc.sequence_window.start;
          const rb = doc.sequence_window.sequence[off] || 'A';
          setAltBase(rb === 'A' ? 'G' : 'A');
          if (firstFv) setQueryInput(firstFv.id);
        }
      })
      .catch((err) => setLoadError(String(err)));
    return () => {
      cancelled = true;
    };
  }, [activeSymbol]);

  const motifHits = useMemo(() => {
    if (!locus || !Object.keys(motifs).length) return [];
    return scanVariantMotifsClient(
      locus.sequence_window.sequence,
      locus.sequence_window.start,
      selectedPos,
      altBase,
      motifs,
      locus.recommended_motifs,
    );
  }, [locus, motifs, selectedPos, altBase]);

  const activeVariantId = customAnalysis?.variant ?? selectedVariant?.id ?? '';
  const activeModalities = selectedVariant?.modalities ?? ['RNA_SEQ', 'DNASE', 'CHIP_TF'];

  const atlasVariantUrl = useMemo(() => {
    if (customAnalysis) return customAnalysis.atlas_urls.variant;
    if (!locus || !activeVariantId) return 'https://deepmind.google.com/science/alphagenome/atlas';
    return buildVariantAtlasUrl({
      variant: activeVariantId,
      biosample,
      modalities: activeModalities,
      focusTf: selectedVariant?.focus_tf,
      interval: `${locus.window.chromosome}:${locus.window.start}-${locus.window.end}`,
    });
  }, [customAnalysis, locus, activeVariantId, biosample, activeModalities, selectedVariant]);

  const atlasPredictionsUrl = useMemo(() => {
    if (customAnalysis) return customAnalysis.atlas_urls.track_predictions;
    if (!locus || !activeVariantId) return 'https://deepmind.google.com/science/alphagenome/atlas/track-predictions';
    const md = activeModalities.some((m) => m.startsWith('SPLICE')) ? 'SPLICE_JUNCTIONS' : 'RNA_SEQ';
    return buildTrackPredictionsUrl({
      variant: activeVariantId,
      interval: `${locus.window.chromosome}:${locus.window.start}-${locus.window.end}`,
      activeModality: md,
      legendTitle: `${locus.symbol} (${biosample})`,
    });
  }, [customAnalysis, locus, activeVariantId, activeModalities, biosample]);

  const handleSelectFeatured = (fv: FeaturedVariant) => {
    setSelectedVariant(fv);
    setCustomAnalysis(null);
    setCustomPos(null);
    setQueryInput(fv.id);
    setQueryError(null);
    if (locus && fv.pos >= locus.sequence_window.start && fv.pos <= locus.sequence_window.end) {
      setSelectedPos(fv.pos);
      setAltBase(fv.alt);
    }
  };

  const handleAnalyzeSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    setQueryError(null);
    const parsed = parseVariantString(queryInput);
    if (!parsed) {
      setQueryError('Enter a valid 1-based GRCh38 variant like chr2:60490908:T>G or chr15:42387805:C>G');
      return;
    }
    setAnalyzing(true);
    try {
      const res = await analyzeVariantDynamic({
        variant: parsed.normalized,
        biosample,
        conditionCurie: locus?.condition_curie,
        gene: locus?.symbol,
        modalities: activeModalities,
        focusTf: selectedVariant?.focus_tf,
      });
      setCustomAnalysis(res);
      setCustomPos(parsed.pos);
      if (
        locus &&
        parsed.chrom === locus.sequence_window.chromosome &&
        parsed.pos >= locus.sequence_window.start &&
        parsed.pos <= locus.sequence_window.end &&
        parsed.alt.length === 1
      ) {
        setSelectedPos(parsed.pos);
        setAltBase(parsed.alt);
      }
    } catch (err) {
      setQueryError(err instanceof Error ? err.message : String(err));
    } finally {
      setAnalyzing(false);
    }
  };

  const handleVcfUpload = async (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const text = await file.text();
    const parsedList: string[] = [];
    for (const line of text.split(/\r?\n/)) {
      if (!line || line.startsWith('#')) continue;
      const cols = line.split(/\t|,|\s+/);
      if (cols.length >= 5) {
        const chrom = cols[0].startsWith('chr') ? cols[0] : `chr${cols[0]}`;
        const pos = cols[1];
        const ref = cols[3];
        const alt = cols[4].split(',')[0];
        const v = parseVariantString(`${chrom}:${pos}:${ref}>${alt}`);
        if (v) parsedList.push(v.normalized);
      }
      if (parsedList.length >= 12) break;
    }
    setVcfVariants(parsedList);
    if (parsedList[0]) {
      setQueryInput(parsedList[0]);
      setQueryError(null);
    } else {
      setQueryError('No valid VCF variant rows found (expected CHROM POS ID REF ALT).');
    }
    e.target.value = '';
  };

  const reportMarkdown = useMemo(() => {
    if (!locus) return '';
    return buildMarkdownReport({
      locus,
      variant: selectedVariant,
      customAnalysis,
      motifHits,
      atlasVariantUrl,
      atlasPredictionsUrl,
    });
  }, [locus, selectedVariant, customAnalysis, motifHits, atlasVariantUrl, atlasPredictionsUrl]);

  return (
    <div className="app-shell">
      <header className="topbar">
        <div className="brand">
          <div className="brand-mark" aria-hidden="true">
            <Compass size={19} strokeWidth={2.2} />
          </div>
          <div>
            <h1 className="brand-title">LocusLens</h1>
            <p className="brand-sub">Interactive Regulatory Genomics &amp; AlphaGenome 2 Workbench (GRCh38)</p>
          </div>
        </div>
        <div className="topbar-right">
          <span className={`status-chip ${health?.alphagenome_key_configured ? 'live' : ''}`}>
            <span className="status-dot" />
            {health?.alphagenome_key_configured
              ? 'AlphaGenome Live Connected'
              : health
                ? 'API Connected · Key Optional'
                : 'Showcase Mode (Real Public Data)'}
          </span>
          <a
            className="btn btn-sm"
            href="https://github.com/parkesdylan37-hub/locuslens"
            target="_blank"
            rel="noreferrer"
          >
            <Github size={14} /> GitHub <ExternalLink size={11} />
          </a>
        </div>
      </header>

      {loadError && (
        <div className="panel" style={{ borderColor: 'var(--danger)', padding: 14, color: 'var(--danger)' }}>
          {loadError}
        </div>
      )}

      {/* Showcase Locus Selector Strip */}
      <nav className="locus-strip" aria-label="Curated showcase loci">
        {index.map((item) => (
          <button
            key={item.symbol}
            type="button"
            className={`locus-card ${item.symbol === activeSymbol ? 'active' : ''}`}
            onClick={() => setActiveSymbol(item.symbol)}
          >
            <div className="locus-card-top">
              <span className="locus-symbol">{item.symbol}</span>
              <span className="locus-chr">{item.chromosome}</span>
            </div>
            <div className="locus-cat">{item.category}</div>
            <div className="locus-meta">
              <span>{item.ccre_count} cCREs</span>
              <span>·</span>
              <span>LOEUF {item.loeuf != null ? item.loeuf.toFixed(2) : '—'}</span>
            </div>
          </button>
        ))}
      </nav>

      {/* Dynamic Input & VCF Bar */}
      <form className="query-bar" onSubmit={handleAnalyzeSubmit}>
        <div className="query-input-wrap">
          <Search size={15} className="query-input-icon" />
          <input
            id="variant-query-input"
            type="text"
            className="query-input"
            placeholder="Paste GRCh38 variant (e.g. chr2:60490908:T>G or chr15:42387805:C>G)"
            value={queryInput}
            onChange={(e) => setQueryInput(e.target.value)}
            aria-label="GRCh38 variant input"
          />
        </div>

        <select
          id="biosample-select"
          className="select-control"
          value={biosample}
          onChange={(e) => setBiosample(e.target.value)}
          aria-label="Biosample or tissue context"
        >
          {BIOSAMPLES.map((b) => (
            <option key={b} value={b}>
              Biosample: {b}
            </option>
          ))}
        </select>

        <input
          ref={fileInputRef}
          type="file"
          accept=".vcf,.tsv,.txt"
          style={{ display: 'none' }}
          onChange={handleVcfUpload}
        />
        <button type="button" className="btn" onClick={() => fileInputRef.current?.click()}>
          <FileUp size={14} /> Load VCF
        </button>

        <button type="submit" className="btn btn-primary" disabled={analyzing}>
          {analyzing ? 'Analyzing…' : 'Analyze Variant'}
        </button>

        {queryError && <div className="query-error">{queryError}</div>}
        {vcfVariants.length > 0 && (
          <div style={{ width: '100%', display: 'flex', flexWrap: 'wrap', gap: 6, marginTop: 2 }}>
            <span style={{ fontSize: 11, color: 'var(--text-muted)', alignSelf: 'center' }}>VCF queue:</span>
            {vcfVariants.map((v) => (
              <button key={v} type="button" className="btn btn-sm mono" onClick={() => setQueryInput(v)}>
                {v}
              </button>
            ))}
          </div>
        )}
      </form>

      {locus && (
        <>
          <section className="locus-summary">
            <div>
              <h2>{locus.title}</h2>
              <p>{locus.tagline}</p>
              <div className="variant-pills">
                {locus.featured_variants.map((fv) => (
                  <button
                    key={fv.id}
                    type="button"
                    className={`variant-pill ${selectedVariant?.id === fv.id && !customAnalysis ? 'active' : ''}`}
                    onClick={() => handleSelectFeatured(fv)}
                  >
                    <span className="mono" style={{ fontWeight: 600 }}>
                      {fv.id}
                    </span>
                    <span style={{ color: 'var(--text-muted)' }}>·</span>
                    <span>{fv.role}</span>
                  </button>
                ))}
              </div>
            </div>
            <div style={{ textAlign: 'right', fontSize: 12, color: 'var(--text-muted)' }}>
              <div className="mono" style={{ fontWeight: 600, color: 'var(--text)' }}>
                {locus.gene_id}
              </div>
              <div className="mono">{locus.structure.transcript_id} (MANE Select)</div>
              <div>
                {locus.structure.exons.length} exons · {locus.structure.protein_length ?? '—'} aa · strand{' '}
                <span className="mono">{locus.structure.strand}</span>
              </div>
            </div>
          </section>

          <LocusGenomeTrack
            locus={locus}
            selectedVariant={selectedVariant}
            customPos={customPos}
            onSelectVariant={handleSelectFeatured}
            onJumpToSeqPos={(pos) => {
              if (pos >= locus.sequence_window.start && pos <= locus.sequence_window.end) {
                setSelectedPos(pos);
              }
            }}
          />

          <div className="workspace-grid">
            <SequenceMotifPanel
              locus={locus}
              motifs={motifs}
              selectedPos={selectedPos}
              altBase={altBase}
              onSelectPos={setSelectedPos}
              onSelectAlt={setAltBase}
              motifHits={motifHits}
            />
            <div>
              <AlphaGenomePanel
                locus={locus}
                selectedVariant={selectedVariant}
                customAnalysis={customAnalysis}
                atlasVariantUrl={atlasVariantUrl}
                atlasPredictionsUrl={atlasPredictionsUrl}
                onOpenReport={() => setShowReport(true)}
              />
              <EvidencePanel locus={locus} selectedVariant={selectedVariant} />
            </div>
          </div>
        </>
      )}

      <footer className="footer">
        <div>
          <strong>Data Provenance:</strong> Ensembl REST, ENCODE SCREEN, GTEx v10, gnomAD v4, ClinVar, dbSNP, UCSC
          phyloP100way, JASPAR 2024, and AlphaGenome Atlas deep links.
        </div>
        <div>
          Research use only — not clinical diagnosis or medical advice.{' '}
          <a href="https://alphagenome.google/terms" target="_blank" rel="noreferrer">
            AlphaGenome Terms
          </a>
        </div>
      </footer>

      {showReport && locus && (
        <ReportModal
          markdown={reportMarkdown}
          filename={`locuslens_${(activeVariantId || locus.symbol).replace(/[^a-zA-Z0-9_-]/g, '_')}.md`}
          onClose={() => setShowReport(false)}
        />
      )}
    </div>
  );
}
