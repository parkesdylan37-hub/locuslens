import React, { useMemo } from 'react';
import { Dna, Sparkles } from 'lucide-react';
import type { JasparMotif, LocusDocument, MotifScanHit } from '../types';
import { scanBestBaselineSites } from '../utils/motifScan';

interface Props {
  locus: LocusDocument;
  motifs: Record<string, JasparMotif>;
  selectedPos: number;
  altBase: string;
  onSelectPos: (pos: number) => void;
  onSelectAlt: (base: string) => void;
  motifHits: MotifScanHit[];
}

export const SequenceMotifPanel: React.FC<Props> = ({
  locus,
  motifs,
  selectedPos,
  altBase,
  onSelectPos,
  onSelectAlt,
  motifHits,
}) => {
  const sw = locus.sequence_window;
  const seq = sw.sequence;

  const phylopMap = useMemo(() => {
    const m = new Map<number, number>();
    for (const pt of sw.conservation) m.set(pt.pos, pt.phylop);
    return m;
  }, [sw.conservation]);

  const variantPosSet = useMemo(() => {
    const s = new Set<number>();
    for (const fv of locus.featured_variants) s.add(fv.pos);
    return s;
  }, [locus.featured_variants]);

  const baselineSites = useMemo(
    () => scanBestBaselineSites(seq, sw.start, motifs, locus.recommended_motifs, 6.0),
    [seq, sw.start, motifs, locus.recommended_motifs],
  );

  // Center visible slice (96 bp) around selectedPos so user always sees crisp nucleotide context
  const windowSize = 96;
  const offset = Math.max(0, Math.min(seq.length - 1, selectedPos - sw.start));
  const sliceStart = Math.max(0, Math.min(seq.length - windowSize, offset - Math.floor(windowSize / 2)));
  const sliceSeq = seq.slice(sliceStart, sliceStart + windowSize);
  const sliceGenomicStart = sw.start + sliceStart;
  const refBase = seq[offset] || 'N';
  const curPhylop = phylopMap.get(selectedPos);

  return (
    <section className="panel" aria-label="Dynamic sequence mutator and JASPAR motif scanner">
      <div className="panel-header">
        <div className="panel-title-group">
          <h3 className="panel-title">
            <Dna size={15} />
            Live Sequence &amp; Motif Delta Scanner
          </h3>
          <p className="panel-subtitle">
            {sw.label} ({sw.chromosome}:{sw.start.toLocaleString()}–{sw.end.toLocaleString()}) · click any base to simulate a mutation
          </p>
        </div>
        <span className="badge badge-neutral mono">JASPAR 2024 PWM</span>
      </div>

      <div className="panel-body">
        <div className="seq-strip" role="listbox" aria-label="GRCh38 DNA sequence window">
          {sliceSeq.split('').map((base, idx) => {
            const pos = sliceGenomicStart + idx;
            const isSel = pos === selectedPos;
            const isVar = variantPosSet.has(pos);
            const pval = phylopMap.get(pos) ?? 0;
            const norm = Math.min(1, Math.abs(pval) / 6.5);
            const h = Math.max(1.5, norm * 10);
            return (
              <button
                key={pos}
                type="button"
                className={`base-cell ${isSel ? 'selected' : ''} ${isVar ? 'is-variant' : ''}`}
                onClick={() => onSelectPos(pos)}
                title={`${sw.chromosome}:${pos.toLocaleString()} (${base}) | phyloP100way: ${pval.toFixed(2)}`}
              >
                <span className={`base-letter base-${base}`}>{isSel && altBase !== refBase ? altBase : base}</span>
                <span className="base-phylop-bar">
                  <span
                    className="base-phylop-fill"
                    style={{
                      height: `${h}px`,
                      top: pval >= 0 ? `${11 - h}px` : '11px',
                      background: pval >= 2 ? '#15803d' : pval >= 0 ? '#84cc16' : '#cbd5e1',
                    }}
                  />
                </span>
                <span className="base-coord-tick">{pos % 10 === 0 ? String(pos).slice(-3) : ''}</span>
              </button>
            );
          })}
        </div>

        <div className="mutator-bar">
          <div>
            <div style={{ fontSize: 12, fontWeight: 600 }}>
              <span className="mono">
                {sw.chromosome}:{selectedPos.toLocaleString()}:{refBase}&gt;{altBase}
              </span>
              {curPhylop != null && (
                <span className={`badge ${curPhylop >= 2 ? 'badge-positive' : 'badge-neutral'}`} style={{ marginLeft: 8 }}>
                  phyloP {curPhylop >= 0 ? '+' : ''}
                  {curPhylop.toFixed(2)}
                </span>
              )}
            </div>
            <div style={{ fontSize: 11.5, color: 'var(--text-muted)' }}>
              {altBase === refBase
                ? 'Choose an alternate base (A/C/G/T) to compute real-time TF binding ΔPWM'
                : 'Simulating single-nucleotide substitution on real GRCh38 sequence (both strands)'}
            </div>
          </div>

          <div className="base-buttons" role="group" aria-label="Alternate allele selector">
            {['A', 'C', 'G', 'T'].map((b) => (
              <button
                key={b}
                type="button"
                className={`base-btn base-${b} ${altBase === b ? 'active' : ''}`}
                onClick={() => onSelectAlt(b)}
              >
                {b}
              </button>
            ))}
          </div>
        </div>

        {motifHits.length > 0 ? (
          <table className="motif-table">
            <thead>
              <tr>
                <th>TF (Matrix)</th>
                <th>Strand</th>
                <th>REF → ALT k-mer</th>
                <th>Scores</th>
                <th>ΔPWM</th>
                <th>Effect</th>
              </tr>
            </thead>
            <tbody>
              {motifHits.map((hit) => (
                <tr key={hit.matrix_id}>
                  <td>
                    <strong>{hit.name}</strong>{' '}
                    <span className="mono" style={{ fontSize: 11, color: 'var(--text-muted)' }}>
                      {hit.matrix_id}
                    </span>
                  </td>
                  <td className="mono">{hit.strand}</td>
                  <td className="mono" style={{ fontSize: 11.5 }}>
                    {hit.ref_kmer} → {hit.alt_kmer}
                  </td>
                  <td className="mono" style={{ fontSize: 11.5 }}>
                    {hit.ref_score} → {hit.alt_score}
                  </td>
                  <td
                    className="mono"
                    style={{
                      fontWeight: 700,
                      color:
                        hit.delta_score <= -1
                          ? 'var(--danger)'
                          : hit.delta_score >= 1
                            ? 'var(--positive)'
                            : 'var(--text-muted)',
                    }}
                  >
                    {hit.delta_score >= 0 ? '+' : ''}
                    {hit.delta_score}
                  </td>
                  <td>
                    <span
                      className={`badge ${
                        hit.effect === 'disrupted'
                          ? 'badge-danger'
                          : hit.effect === 'created_or_enhanced'
                            ? 'badge-positive'
                            : 'badge-neutral'
                      }`}
                    >
                      {hit.effect === 'disrupted'
                        ? 'Disrupted'
                        : hit.effect === 'created_or_enhanced'
                          ? 'Created / ↑'
                          : 'Neutral'}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        ) : null}

        {baselineSites.length > 0 && (
          <div style={{ marginTop: 12 }}>
            <div
              style={{
                fontSize: 11,
                fontWeight: 600,
                color: 'var(--text-muted)',
                textTransform: 'uppercase',
                letterSpacing: '0.03em',
                marginBottom: 6,
                display: 'flex',
                alignItems: 'center',
                gap: 5,
              }}
            >
              <Sparkles size={12} /> Top Reference Motif Sites in Window (click to jump)
            </div>
            <div style={{ display: 'flex', flexWrap: 'wrap', gap: 6 }}>
              {baselineSites.slice(0, 6).map((site, i) => (
                <button
                  key={`${site.matrix_id}-${site.start}-${i}`}
                  type="button"
                  className="btn btn-sm"
                  onClick={() => onSelectPos(Math.round((site.start + site.end) / 2))}
                >
                  <strong>{site.name}</strong>
                  <span className="mono" style={{ fontSize: 10.5, color: 'var(--text-muted)' }}>
                    {site.kmer} ({site.strand}) {site.score}
                  </span>
                </button>
              ))}
            </div>
          </div>
        )}
      </div>
    </section>
  );
};
