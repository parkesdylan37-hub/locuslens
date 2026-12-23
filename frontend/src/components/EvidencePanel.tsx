import React, { useState } from 'react';
import { Database } from 'lucide-react';
import type { FeaturedVariant, LocusDocument } from '../types';

interface Props {
  locus: LocusDocument;
  selectedVariant: FeaturedVariant | null;
}

type TabKey = 'variant' | 'gtex' | 'clinvar' | 'constraint';

function clinvarBadge(sig: string): string {
  const s = sig.toLowerCase();
  if (s.includes('pathogenic')) return 'badge-danger';
  if (s.includes('benign')) return 'badge-positive';
  if (s.includes('uncertain')) return 'badge-warning';
  return 'badge-neutral';
}

export const EvidencePanel: React.FC<Props> = ({ locus, selectedVariant }) => {
  const [tab, setTab] = useState<TabKey>('variant');
  const [cvFilter, setCvFilter] = useState('');

  const maxTpm = Math.max(...locus.gtex_tissues.map((t) => t.median_tpm), 1);
  const loeuf = locus.gnomad_constraint.oe_lof_upper;
  const pli = locus.gnomad_constraint.pli;
  const filteredClinvar = locus.clinvar_variants.filter(
    (c) =>
      !cvFilter.trim() ||
      c.title.toLowerCase().includes(cvFilter.toLowerCase()) ||
      c.clinical_significance.toLowerCase().includes(cvFilter.toLowerCase()) ||
      c.molecular_consequences.join(' ').toLowerCase().includes(cvFilter.toLowerCase()),
  );

  return (
    <section className="panel" aria-label="Multi-database genomics evidence panel">
      <div className="panel-header">
        <div className="panel-title-group">
          <h3 className="panel-title">
            <Database size={15} />
            Multi-Database Evidence
          </h3>
          <p className="panel-subtitle">
            Real annotations from Ensembl VEP, gnomAD v4, GTEx v10, and ClinVar
          </p>
        </div>
      </div>

      <div className="tabs" role="tablist">
        <button
          role="tab"
          aria-selected={tab === 'variant'}
          className={`tab-btn ${tab === 'variant' ? 'active' : ''}`}
          onClick={() => setTab('variant')}
        >
          VEP &amp; gnomAD
        </button>
        <button
          role="tab"
          aria-selected={tab === 'gtex'}
          className={`tab-btn ${tab === 'gtex' ? 'active' : ''}`}
          onClick={() => setTab('gtex')}
        >
          GTEx v10 ({locus.gtex_tissues.length})
        </button>
        <button
          role="tab"
          aria-selected={tab === 'clinvar'}
          className={`tab-btn ${tab === 'clinvar' ? 'active' : ''}`}
          onClick={() => setTab('clinvar')}
        >
          ClinVar ({locus.clinvar_variants.length})
        </button>
        <button
          role="tab"
          aria-selected={tab === 'constraint'}
          className={`tab-btn ${tab === 'constraint' ? 'active' : ''}`}
          onClick={() => setTab('constraint')}
        >
          Gene Constraint
        </button>
      </div>

      <div className="panel-body">
        {tab === 'variant' && (
          <div>
            {!selectedVariant ? (
              <p style={{ color: 'var(--text-muted)', margin: 0 }}>Select a featured variant pin to inspect VEP &amp; gnomAD data.</p>
            ) : (
              <>
                <div style={{ marginBottom: 10 }}>
                  <div style={{ fontWeight: 600, fontSize: 13 }}>{selectedVariant.label}</div>
                  <div style={{ fontSize: 12, color: 'var(--text-secondary)', marginTop: 2 }}>
                    {selectedVariant.clinical_note}
                  </div>
                </div>

                {selectedVariant.vep ? (
                  <div className="metric-row">
                    <div className="metric-box">
                      <div className="metric-label">Consequence</div>
                      <div className="metric-value" style={{ fontSize: 12 }}>
                        {(selectedVariant.vep.most_severe_consequence ?? '—').replace(/_/g, ' ')}
                      </div>
                      <div className="metric-sub mono">
                        {selectedVariant.vep.amino_acids ? `AA: ${selectedVariant.vep.amino_acids}` : 'Non-coding'}
                      </div>
                    </div>
                    <div className="metric-box">
                      <div className="metric-label">AlphaMissense</div>
                      <div className="metric-value">
                        {selectedVariant.vep.alphamissense_score != null
                          ? selectedVariant.vep.alphamissense_score.toFixed(3)
                          : 'N/A'}
                      </div>
                      <div className="metric-sub">{selectedVariant.vep.alphamissense_class ?? 'Coding-only metric'}</div>
                    </div>
                    <div className="metric-box">
                      <div className="metric-label">Conservation</div>
                      <div className="metric-value">
                        {selectedVariant.vep.conservation != null ? selectedVariant.vep.conservation.toFixed(2) : '—'}
                      </div>
                      <div className="metric-sub">
                        LOEUF: {selectedVariant.vep.loeuf != null ? selectedVariant.vep.loeuf.toFixed(3) : '—'}
                      </div>
                    </div>
                  </div>
                ) : (
                  <p style={{ fontSize: 12, color: 'var(--text-muted)' }}>
                    No canonical coding VEP annotation (intergenic/upstream regulatory locus).
                  </p>
                )}

                {selectedVariant.gnomad ? (
                  <div>
                    <div className="metric-label" style={{ marginBottom: 6 }}>
                      gnomAD v4 {selectedVariant.gnomad.dataset} — Global AF{' '}
                      <span className="mono">{selectedVariant.gnomad.af.toExponential(3)}</span> (AC{' '}
                      {selectedVariant.gnomad.ac.toLocaleString()} / AN {selectedVariant.gnomad.an.toLocaleString()})
                    </div>
                    <div className="bar-list">
                      {selectedVariant.gnomad.populations.slice(0, 6).map((p) => {
                        const maxPopAf = Math.max(...selectedVariant.gnomad!.populations.map((x) => x.af), 0.0001);
                        return (
                          <div key={p.population} className="bar-row" style={{ gridTemplateColumns: '64px minmax(0,1fr) 82px' }}>
                            <span className="bar-label mono">{p.population}</span>
                            <div className="bar-track">
                              <div className="bar-fill" style={{ width: `${Math.min(100, (p.af / maxPopAf) * 100)}%` }} />
                            </div>
                            <span className="bar-val">{(p.af * 100).toFixed(2)}%</span>
                          </div>
                        );
                      })}
                    </div>
                  </div>
                ) : (
                  <p style={{ fontSize: 12, color: 'var(--text-muted)', margin: '8px 0 0' }}>
                    Variant absent from gnomAD v4 reference cohort (ultra-rare or private allele).
                  </p>
                )}
              </>
            )}
          </div>
        )}

        {tab === 'gtex' && (
          <div>
            <div className="metric-label" style={{ marginBottom: 8 }}>
              Top Baseline Tissues — GTEx v10 Median Expression (TPM)
            </div>
            <div className="bar-list">
              {locus.gtex_tissues.map((t) => (
                <div key={t.tissue} className="bar-row">
                  <span className="bar-label" title={`${t.tissue} (${t.ontology_id})`}>
                    {t.tissue.replace(/_/g, ' ')}
                  </span>
                  <div className="bar-track">
                    <div className="bar-fill teal" style={{ width: `${Math.max(2, (t.median_tpm / maxTpm) * 100)}%` }} />
                  </div>
                  <span className="bar-val">{t.median_tpm.toLocaleString(undefined, { maximumFractionDigits: 1 })}</span>
                </div>
              ))}
            </div>
          </div>
        )}

        {tab === 'clinvar' && (
          <div>
            <input
              type="text"
              className="query-input"
              style={{ paddingLeft: 12, marginBottom: 10 }}
              placeholder="Filter ClinVar (splice, pathogenic, UTR...)"
              value={cvFilter}
              onChange={(e) => setCvFilter(e.target.value)}
            />
            <div className="data-table-wrap">
              <table className="data-table">
                <thead>
                  <tr>
                    <th style={{ width: 64 }}>ID</th>
                    <th style={{ width: 112 }}>Class</th>
                    <th>HGVS / Title</th>
                    <th style={{ width: 105 }}>Conseq.</th>
                  </tr>
                </thead>
                <tbody>
                  {filteredClinvar.map((cv) => (
                    <tr key={cv.variant_id}>
                      <td className="mono">
                        <a
                          href={`https://www.ncbi.nlm.nih.gov/clinvar/variation/${cv.variant_id}/`}
                          target="_blank"
                          rel="noreferrer"
                        >
                          {cv.variant_id}
                        </a>
                      </td>
                      <td>
                        <span className={`badge ${clinvarBadge(cv.clinical_significance)}`} style={{ whiteSpace: 'normal' }}>
                          {cv.clinical_significance}
                        </span>
                      </td>
                      <td className="mono" style={{ fontSize: 10.5, overflowWrap: 'anywhere' }}>
                        {cv.title}
                      </td>
                      <td style={{ fontSize: 10.5, color: 'var(--text-secondary)', overflowWrap: 'anywhere' }}>
                        {cv.molecular_consequences.slice(0, 2).join(', ') || '—'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        )}

        {tab === 'constraint' && (
          <div>
            <div className="metric-row">
              <div className="metric-box">
                <div className="metric-label">pLI</div>
                <div className="metric-value">{pli != null ? (pli < 0.01 ? pli.toExponential(2) : pli.toFixed(3)) : '—'}</div>
                <div className="metric-sub">LoF intolerance prob.</div>
              </div>
              <div className="metric-box">
                <div className="metric-label">LOEUF</div>
                <div className="metric-value">{loeuf != null ? loeuf.toFixed(3) : '—'}</div>
                <div className="metric-sub">
                  {loeuf != null && loeuf < 0.6 ? 'Strongly constrained' : 'LoF tolerant'}
                </div>
              </div>
              <div className="metric-box">
                <div className="metric-label">Missense o/e</div>
                <div className="metric-value">
                  {locus.gnomad_constraint.oe_mis != null ? locus.gnomad_constraint.oe_mis.toFixed(2) : '—'}
                </div>
                <div className="metric-sub">
                  upper: {locus.gnomad_constraint.oe_mis_upper?.toFixed(2) ?? '—'}
                </div>
              </div>
            </div>
            <p style={{ margin: 0, fontSize: 12, color: 'var(--text-secondary)' }}>
              Lower LOEUF (&lt; 0.6) indicates depletion of loss-of-function variants in human populations (e.g.,{' '}
              <code>BCL11A</code> LOEUF 0.11 vs. drug target <code>PCSK9</code> LOEUF 1.14). Source: gnomAD v4.
            </p>
          </div>
        )}
      </div>
    </section>
  );
};
