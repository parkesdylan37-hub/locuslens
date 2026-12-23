import React from 'react';
import { Activity, AlertTriangle, CheckCircle2, ExternalLink } from 'lucide-react';
import type { DynamicVariantAnalysis, FeaturedVariant, LocusDocument } from '../types';

interface Props {
  locus: LocusDocument;
  selectedVariant: FeaturedVariant | null;
  customAnalysis: DynamicVariantAnalysis | null;
  atlasVariantUrl: string;
  atlasPredictionsUrl: string;
  onOpenReport: () => void;
}

/**
 * Phrase a percentile rank so both ends read correctly. A rank of 1.2 means
 * the variant scores above only 1.2% of variants; calling that "top 98.8%"
 * would read as strong while meaning the opposite.
 */
const describeRank = (rank?: number | null): string => {
  if (rank == null) return 'Uncalibrated raw score';
  if (rank >= 50) return `Top ${(100 - rank).toFixed(2)}% of SNVs`;
  return `Bottom ${rank.toFixed(2)}% of SNVs`;
};

export const AlphaGenomePanel: React.FC<Props> = ({
  locus,
  selectedVariant,
  customAnalysis,
  atlasVariantUrl,
  atlasPredictionsUrl,
  onOpenReport,
}) => {
  const ag = customAnalysis?.alphagenome ?? selectedVariant?.alphagenome;
  const activeVar = customAnalysis?.variant ?? selectedVariant?.id ?? locus.symbol;
  const populated = ag && (ag.status === 'populated' || ag.status === 'ok');
  const maxImp = populated && ag.features.length
    ? Math.max(...ag.features.map((f) => Math.abs(f.importance)), 0.001)
    : 1;

  return (
    <section className="panel" aria-label="AlphaGenome 2 variant impact and Atlas links">
      <div className="panel-header">
        <div className="panel-title-group">
          <h3 className="panel-title">
            <Activity size={15} />
            AlphaGenome 2 &amp; Atlas AVI
          </h3>
          <p className="panel-subtitle">
            Molecular impact predictions &amp; deep links for <span className="mono">{activeVar}</span>
          </p>
        </div>
        <button className="btn btn-sm" onClick={onOpenReport}>
          Export Report
        </button>
      </div>

      <div className="panel-body">
        {customAnalysis?.ref_check && (
          <div style={{ marginBottom: 10, display: 'flex', alignItems: 'center', gap: 8, fontSize: 12 }}>
            {customAnalysis.ref_check.ref_match ? (
              <span className="badge badge-positive">
                <CheckCircle2 size={12} /> GRCh38 REF Verified ({customAnalysis.ref_check.observed_ref})
              </span>
            ) : (
              <span className="badge badge-danger">
                <AlertTriangle size={12} /> REF Mismatch (expected {customAnalysis.ref_check.expected_ref}, Ensembl has{' '}
                {customAnalysis.ref_check.observed_ref})
              </span>
            )}
            <span className="mono" style={{ color: 'var(--text-muted)', fontSize: 11 }}>
              source: {customAnalysis.source}
            </span>
          </div>
        )}

        {populated ? (
          <>
            <div className="metric-row">
              <div className="metric-box">
                <div className="metric-label">AVI Score</div>
                <div className="metric-value">{ag.avi_raw?.toFixed(3) ?? '—'}</div>
                <div className="metric-sub">{describeRank(ag.percentile_rank)}</div>
              </div>
              <div className="metric-box">
                <div className="metric-label">Top Modality</div>
                <div className="metric-value" style={{ fontSize: 14 }}>
                  {ag.top_modality ?? '—'}
                </div>
                <div className="metric-sub">Leading attribution</div>
              </div>
              <div className="metric-box">
                <div className="metric-label">Condition</div>
                <div className="metric-value" style={{ fontSize: 11.5 }}>
                  {ag.condition ?? locus.condition_curie}
                </div>
                <div className="metric-sub">{locus.default_biosample}</div>
              </div>
            </div>

            {ag.features.length > 0 && (
              <div style={{ marginTop: 10 }}>
                <div className="metric-label" style={{ marginBottom: 8 }}>
                  AVI Feature Attribution Weights
                </div>
                <div className="bar-list">
                  {ag.features.slice(0, 8).map((f) => (
                    <div key={f.modality} className="bar-row">
                      <span className="bar-label" title={f.modality}>
                        {f.modality}
                      </span>
                      <div className="bar-track">
                        <div
                          className={`bar-fill ${f.importance < 0 ? 'rose' : 'teal'}`}
                          style={{ width: `${Math.min(100, (Math.abs(f.importance) / maxImp) * 100)}%` }}
                        />
                      </div>
                      <span className="bar-val">
                        {f.importance >= 0 ? '+' : ''}
                        {f.importance.toFixed(3)}
                      </span>
                    </div>
                  ))}
                </div>
              </div>
            )}

            {ag.v2_scores && ag.v2_scores.length > 0 && (
              <table className="motif-table">
                <thead>
                  <tr>
                    <th>Modality</th>
                    <th>Raw Score</th>
                    <th>Track / Provenance</th>
                  </tr>
                </thead>
                <tbody>
                  {ag.v2_scores.map((s) => (
                    <tr key={s.output_type}>
                      <td className="mono">{s.output_type}</td>
                      <td className="mono">{s.raw_score}</td>
                      <td style={{ fontSize: 11, color: 'var(--text-muted)' }}>
                        {s.track_name || '—'} {s.imputation_mode ? `(${s.imputation_mode})` : ''}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            )}
          </>
        ) : (
          <div className="ag-callout">
            <div style={{ fontWeight: 600, color: 'var(--text)', marginBottom: 4 }}>
              Live AlphaGenome 2 scoring ready — awaiting <code>ALPHAGENOME_API_KEY</code>
            </div>
            <p style={{ margin: 0 }}>
              LocusLens never fabricates model predictions. All genomic tracks, ENCODE cCREs, phyloP100way, GTEx v10,
              gnomAD v4, Ensembl VEP, ClinVar, and JASPAR ΔPWM scores shown here are real public data. Populate live
              AlphaGenome 2 + 18-modality AVI attributions anytime:
            </p>
            <pre>uv run scripts/curate_alphagenome.py --loci {locus.symbol}</pre>
          </div>
        )}

        <div className="ag-links">
          <a className="btn btn-sm btn-primary" href={atlasVariantUrl} target="_blank" rel="noreferrer">
            Open in Atlas <ExternalLink size={12} />
          </a>
          <a className="btn btn-sm" href={atlasPredictionsUrl} target="_blank" rel="noreferrer">
            REF vs ALT Tracks <ExternalLink size={12} />
          </a>
          <a className="btn btn-sm btn-ghost" href="https://alphagenome.google/api" target="_blank" rel="noreferrer">
            Get API Key
          </a>
        </div>

        <p style={{ margin: '10px 0 0', fontSize: 11, color: 'var(--text-muted)' }}>
          Research use only (<a href="https://alphagenome.google/terms" target="_blank" rel="noreferrer">terms</a>).
          Splicing deep links automatically co-plot continuous <code>RNA_SEQ</code> alongside junction tracks to detect
          abundance/NMD changes.
        </p>
      </div>
    </section>
  );
};
