import React, { useMemo, useRef, useState } from 'react';
import { Focus, Layers, Minus, Plus, RotateCcw } from 'lucide-react';
import type { CcreElement, FeaturedVariant, LocusDocument } from '../types';

interface Props {
  locus: LocusDocument;
  selectedVariant: FeaturedVariant | null;
  customPos: number | null;
  onSelectVariant: (v: FeaturedVariant) => void;
  onJumpToSeqPos: (pos: number) => void;
}

const WIDTH = 920;
const PAD_L = 108;
const PAD_R = 24;
const PLOT_W = WIDTH - PAD_L - PAD_R;

function ccreColor(group: string): string {
  const g = group.toUpperCase();
  if (g.includes('PLS')) return '#e11d48';
  if (g.includes('PELS')) return '#d97706';
  if (g.includes('DELS')) return '#ca8a04';
  if (g.includes('CTCF')) return '#0d9488';
  return '#64748b';
}

function fmtCoord(n: number): string {
  return n.toLocaleString();
}

export const LocusGenomeTrack: React.FC<Props> = ({
  locus,
  selectedVariant,
  customPos,
  onSelectVariant,
  onJumpToSeqPos,
}) => {
  const baseStart = locus.window.start;
  const baseEnd = locus.window.end;
  const [view, setView] = useState<{ start: number; end: number }>({
    start: baseStart,
    end: baseEnd,
  });
  const [tooltip, setTooltip] = useState<{ x: number; y: number; title: string; lines: string[] } | null>(null);
  const dragRef = useRef<{ x: number; start: number; end: number } | null>(null);
  const wrapRef = useRef<HTMLDivElement | null>(null);

  // Reset viewport when switching loci
  React.useEffect(() => {
    setView({ start: locus.window.start, end: locus.window.end });
  }, [locus.symbol, locus.window.start, locus.window.end]);

  const span = Math.max(100, view.end - view.start);
  const xOf = (pos: number) => PAD_L + ((pos - view.start) / span) * PLOT_W;

  const zoom = (factor: number) => {
    const center = (view.start + view.end) / 2;
    const maxSpan = (baseEnd - baseStart) * 1.4;
    const nextSpan = Math.min(maxSpan, Math.max(250, span * factor));
    setView({
      start: Math.round(center - nextSpan / 2),
      end: Math.round(center + nextSpan / 2),
    });
  };

  const focusSeqWindow = () => {
    const sw = locus.sequence_window;
    const pad = Math.round((sw.end - sw.start) * 0.9);
    setView({ start: sw.start - pad, end: sw.end + pad });
  };

  const handleMouseDown = (e: React.MouseEvent) => {
    if (e.button !== 0) return;
    dragRef.current = { x: e.clientX, start: view.start, end: view.end };
  };

  const handleMouseMove = (e: React.MouseEvent) => {
    if (!dragRef.current || !wrapRef.current) return;
    const rect = wrapRef.current.getBoundingClientRect();
    const dx = e.clientX - dragRef.current.x;
    const bpPerPx = (dragRef.current.end - dragRef.current.start) / (rect.width * (PLOT_W / WIDTH));
    const shift = Math.round(-dx * bpPerPx);
    setView({
      start: dragRef.current.start + shift,
      end: dragRef.current.end + shift,
    });
  };

  const handleMouseUp = () => {
    dragRef.current = null;
  };

  const showTip = (e: React.MouseEvent, title: string, lines: string[]) => {
    if (!wrapRef.current) return;
    const rect = wrapRef.current.getBoundingClientRect();
    setTooltip({
      x: Math.min(rect.width - 260, Math.max(12, e.clientX - rect.left + 12)),
      y: Math.max(8, e.clientY - rect.top - 10),
      title,
      lines,
    });
  };

  const ticks = useMemo(() => {
    const count = 6;
    const arr = [];
    for (let i = 0; i <= count; i++) {
      const p = Math.round(view.start + (span * i) / count);
      arr.push({ pos: p, x: xOf(p) });
    }
    return arr;
  }, [view.start, view.end, span]);

  const visibleCcres = useMemo(
    () => locus.ccres.filter((c) => c.end >= view.start && c.start <= view.end),
    [locus.ccres, view.start, view.end],
  );

  const visiblePhylop = useMemo(() => {
    const pts = locus.sequence_window.conservation.filter((p) => p.pos >= view.start && p.pos <= view.end);
    if (pts.length <= 220) return pts;
    const step = Math.ceil(pts.length / 220);
    return pts.filter((_, i) => i % step === 0);
  }, [locus.sequence_window.conservation, view.start, view.end]);

  const { exons, cds_start, cds_end, strand, start: txStart, end: txEnd } = locus.structure;
  const swStart = locus.sequence_window.start;
  const swEnd = locus.sequence_window.end;

  return (
    <section className="panel" aria-label="Interactive genomic locus browser">
      <div className="panel-header">
        <div className="panel-title-group">
          <h3 className="panel-title">
            <Layers size={15} />
            Interactive Locus Browser
            <span className="badge badge-neutral mono">
              {locus.window.chromosome}:{fmtCoord(view.start)}–{fmtCoord(view.end)}
            </span>
            <span className="badge badge-accent mono">{fmtCoord(span)} bp</span>
          </h3>
          <p className="panel-subtitle">
            Drag to pan, zoom to inspect exons &amp; ENCODE cCREs, or hover elements for experimental Z-scores
          </p>
        </div>
        <div style={{ display: 'flex', gap: 6, flexWrap: 'wrap' }}>
          <button className="btn btn-sm" onClick={() => zoom(0.5)} title="Zoom in">
            <Plus size={13} /> Zoom In
          </button>
          <button className="btn btn-sm" onClick={() => zoom(1.8)} title="Zoom out">
            <Minus size={13} /> Zoom Out
          </button>
          <button className="btn btn-sm" onClick={focusSeqWindow} title="Focus sequence & motif window">
            <Focus size={13} /> Focus Seq Window
          </button>
          <button
            className="btn btn-sm"
            onClick={() => setView({ start: baseStart, end: baseEnd })}
            title="Reset full locus view"
          >
            <RotateCcw size={13} /> Reset
          </button>
        </div>
      </div>

      <div
        ref={wrapRef}
        className="genome-browser-wrap"
        onMouseDown={handleMouseDown}
        onMouseMove={handleMouseMove}
        onMouseUp={handleMouseUp}
        onMouseLeave={() => {
          handleMouseUp();
          setTooltip(null);
        }}
      >
        <svg viewBox={`0 0 ${WIDTH} 252`} className="genome-svg" role="img" aria-label={`${locus.symbol} genomic tracks`}>
          <defs>
            <clipPath id="track-clip">
              <rect x={PAD_L} y={0} width={PLOT_W} height={252} />
            </clipPath>
          </defs>

          {/* Background alternating lanes */}
          <rect x={PAD_L} y={32} width={PLOT_W} height={54} fill="#fafbfd" />
          <rect x={PAD_L} y={96} width={PLOT_W} height={44} fill="#ffffff" />
          <rect x={PAD_L} y={150} width={PLOT_W} height={52} fill="#fafbfd" />
          <rect x={PAD_L} y={210} width={PLOT_W} height={32} fill="#ffffff" />

          {/* Left track labels */}
          <text x={14} y={55} fontSize={11} fontWeight={600} fill="#0f172a">
            {locus.symbol}
          </text>
          <text x={14} y={70} fontSize={9.5} fontFamily="JetBrains Mono, monospace" fill="#64748b">
            MANE ({strand})
          </text>

          <text x={14} y={115} fontSize={11} fontWeight={600} fill="#0f172a">
            ENCODE cCREs
          </text>
          <text x={14} y={129} fontSize={9.5} fill="#64748b">
            {visibleCcres.length} in view
          </text>

          <text x={14} y={172} fontSize={11} fontWeight={600} fill="#0f172a">
            phyloP100way
          </text>
          <text x={14} y={186} fontSize={9.5} fill="#64748b">
            UCSC vertebrate
          </text>

          <text x={14} y={229} fontSize={11} fontWeight={600} fill="#0f172a">
            Variants
          </text>

          {/* Subtle horizontal dividers */}
          {[32, 92, 146, 206, 244].map((y) => (
            <line key={y} x1={0} x2={WIDTH} y1={y} y2={y} stroke="#e2e8f0" strokeWidth={1} />
          ))}

          {/* Ruler */}
          <line x1={PAD_L} x2={PAD_L + PLOT_W} y1={24} y2={24} stroke="#cbd5e1" strokeWidth={1} />
          {ticks.map((t, idx) => (
            <g key={idx}>
              <line x1={t.x} x2={t.x} y1={20} y2={244} stroke="#f1f5f9" strokeWidth={1} />
              <text
                x={t.x}
                y={14}
                textAnchor={idx === 0 ? 'start' : idx === ticks.length - 1 ? 'end' : 'middle'}
                fontSize={9.5}
                fontFamily="JetBrains Mono, monospace"
                fill="#64748b"
              >
                {fmtCoord(t.pos)}
              </text>
            </g>
          ))}

          <g clipPath="url(#track-clip)">
            {/* Active base-pair sequence window highlight */}
            <rect
              x={xOf(swStart)}
              y={32}
              width={Math.max(4, xOf(swEnd) - xOf(swStart))}
              height={212}
              fill="rgba(11, 107, 203, 0.08)"
              stroke="#0b6bcb"
              strokeDasharray="3 3"
              strokeWidth={1}
            />

            {/* Gene intron backbone */}
            <line
              x1={xOf(txStart)}
              x2={xOf(txEnd)}
              y1={59}
              y2={59}
              stroke="#1e293b"
              strokeWidth={2}
            />
            {/* Strand chevrons */}
            {Array.from({ length: 12 }).map((_, i) => {
              const cx = xOf(txStart + ((txEnd - txStart) * (i + 0.5)) / 12);
              const dir = strand === '+' ? 3 : -3;
              return (
                <polyline
                  key={i}
                  points={`${cx - dir},55 ${cx + dir},59 ${cx - dir},63`}
                  fill="none"
                  stroke="#64748b"
                  strokeWidth={1.2}
                />
              );
            })}

            {/* Exons & CDS/UTR */}
            {exons.map((ex) => {
              const exX = xOf(ex.start);
              const exW = Math.max(3, xOf(ex.end) - exX);
              const hasCds = cds_start != null && cds_end != null && ex.end >= cds_start && ex.start <= cds_end;
              const cStart = hasCds ? Math.max(ex.start, cds_start!) : 0;
              const cEnd = hasCds ? Math.min(ex.end, cds_end!) : 0;
              return (
                <g
                  key={ex.id}
                  style={{ cursor: 'pointer' }}
                  onMouseMove={(e) =>
                    showTip(e, `${locus.symbol} Exon ${ex.exon_number} (${ex.id})`, [
                      `GRCh38: ${locus.window.chromosome}:${fmtCoord(ex.start)}-${fmtCoord(ex.end)}`,
                      `Length: ${fmtCoord(ex.length)} bp | Strand: ${strand}`,
                      hasCds ? `CDS overlap: ${fmtCoord(cStart)}-${fmtCoord(cEnd)}` : 'UTR only',
                    ])
                  }
                  onClick={() => onJumpToSeqPos(Math.round((ex.start + ex.end) / 2))}
                >
                  <rect x={exX} y={51} width={exW} height={16} rx={1.5} fill="#64748b" />
                  {hasCds && (
                    <rect
                      x={xOf(cStart)}
                      y={46}
                      width={Math.max(2.5, xOf(cEnd) - xOf(cStart))}
                      height={26}
                      rx={2}
                      fill="#0f172a"
                    />
                  )}
                </g>
              );
            })}

            {/* ENCODE cCREs */}
            {visibleCcres.map((c: CcreElement) => {
              const cx = xOf(c.start);
              const cw = Math.max(4, xOf(c.end) - cx);
              const fill = ccreColor(c.group);
              return (
                <rect
                  key={c.accession}
                  x={cx}
                  y={107}
                  width={cw}
                  height={22}
                  rx={2.5}
                  fill={fill}
                  fillOpacity={0.88}
                  stroke={fill}
                  strokeWidth={0.5}
                  style={{ cursor: 'pointer' }}
                  onMouseMove={(e) =>
                    showTip(e, `ENCODE cCRE ${c.accession} (${c.group})`, [
                      `Span: ${c.chromosome}:${fmtCoord(c.start)}-${fmtCoord(c.end)}`,
                      `Max Z — DNase: ${c.dnase_z} | ATAC: ${c.atac_z}`,
                      `H3K4me3: ${c.h3k4me3_z} | H3K27ac: ${c.h3k27ac_z} | CTCF: ${c.ctcf_z}`,
                    ])
                  }
                />
              );
            })}

            {/* phyloP100way conservation skyline */}
            <line x1={PAD_L} x2={PAD_L + PLOT_W} y1={182} y2={182} stroke="#cbd5e1" strokeWidth={0.8} />
            {visiblePhylop.map((pt) => {
              const px = xOf(pt.pos);
              const val = Math.max(-4, Math.min(8, pt.phylop));
              const h = Math.abs(val) * 3.2;
              const y = val >= 0 ? 182 - h : 182;
              return (
                <rect
                  key={pt.pos}
                  x={px - 0.9}
                  y={y}
                  width={Math.max(1.8, (PLOT_W / Math.max(visiblePhylop.length, 60)) * 0.9)}
                  height={Math.max(1, h)}
                  fill={val >= 2 ? '#15803d' : val >= 0 ? '#65a30d' : '#94a3b8'}
                  fillOpacity={0.85}
                />
              );
            })}

            {/* Featured variants */}
            {locus.featured_variants.map((fv) => {
              const vx = xOf(fv.pos);
              const active = selectedVariant?.id === fv.id;
              return (
                <g
                  key={fv.id}
                  style={{ cursor: 'pointer' }}
                  onClick={() => onSelectVariant(fv)}
                  onMouseMove={(e) =>
                    showTip(e, `${fv.id}${fv.rsid ? ` (${fv.rsid})` : ''}`, [
                      fv.label,
                      `Role: ${fv.role}`,
                      'Click to load evidence & AlphaGenome Atlas link',
                    ])
                  }
                >
                  <line
                    x1={vx}
                    x2={vx}
                    y1={32}
                    y2={224}
                    stroke={active ? '#be123c' : '#94a3b8'}
                    strokeWidth={active ? 1.8 : 1}
                    strokeDasharray={active ? 'none' : '2 3'}
                  />
                  <circle
                    cx={vx}
                    cy={225}
                    r={active ? 7 : 5.5}
                    fill={active ? '#be123c' : '#0b6bcb'}
                    stroke="#ffffff"
                    strokeWidth={2}
                  />
                </g>
              );
            })}

            {/* Custom user variant pin */}
            {customPos != null && customPos >= view.start && customPos <= view.end && (
              <g>
                <line
                  x1={xOf(customPos)}
                  x2={xOf(customPos)}
                  y1={32}
                  y2={226}
                  stroke="#d97706"
                  strokeWidth={2}
                />
                <polygon
                  points={`${xOf(customPos)},214 ${xOf(customPos) - 6},226 ${xOf(customPos) + 6},226`}
                  fill="#d97706"
                  stroke="#ffffff"
                  strokeWidth={1.2}
                />
              </g>
            )}
          </g>
        </svg>

        {tooltip && (
          <div className="track-tooltip" style={{ left: tooltip.x, top: tooltip.y }}>
            <div style={{ fontWeight: 700, marginBottom: 3 }}>{tooltip.title}</div>
            {tooltip.lines.map((ln, idx) => (
              <div key={idx} style={{ color: '#cbd5e1' }}>
                {ln}
              </div>
            ))}
          </div>
        )}
      </div>

      <div className="track-legend">
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#0f172a' }} /> CDS Exon
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#64748b' }} /> UTR
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#e11d48' }} /> PLS (Promoter)
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#d97706' }} /> pELS (Proximal Enhancer)
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#ca8a04' }} /> dELS (Distal Enhancer)
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: '#0d9488' }} /> CTCF / Insulator
        </span>
        <span className="legend-item">
          <span className="legend-swatch" style={{ background: 'rgba(11, 107, 203, 0.2)', border: '1px dashed #0b6bcb' }} /> Seq / Motif Window
        </span>
      </div>
    </section>
  );
};
