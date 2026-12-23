import type { DynamicVariantAnalysis, FeaturedVariant, LocusDocument, MotifScanHit } from '../types';
import { percentileRankOf, rankPhrase } from './percentileRank';

const rankText = (ag: Parameters<typeof percentileRankOf>[0]): string => {
  const rank = percentileRankOf(ag);
  return rank != null ? ` (${rankPhrase(rank)})` : '';
};

export function buildMarkdownReport(opts: {
  locus: LocusDocument;
  variant: FeaturedVariant | null;
  customAnalysis: DynamicVariantAnalysis | null;
  motifHits: MotifScanHit[];
  atlasVariantUrl: string;
  atlasPredictionsUrl: string;
}): string {
  const { locus, variant, customAnalysis, motifHits, atlasVariantUrl, atlasPredictionsUrl } = opts;
  const vId = customAnalysis?.variant ?? variant?.id ?? `${locus.window.chromosome}:${locus.window.start}-${locus.window.end}`;
  const biosample = customAnalysis?.biosample ?? locus.default_biosample;

  const lines = [
    `# LocusLens Molecular Report — ${vId}`,
    '',
    `> **Research Use Only:** Molecular and functional annotations only — not clinical diagnosis or medical advice. AlphaGenome terms: https://alphagenome.google/terms`,
    '',
    `- **Locus:** \`${locus.symbol}\` (\`${locus.gene_id}\`, \`${locus.structure.transcript_id}\`, strand \`${locus.structure.strand}\`, GRCh38)`,
    `- **Biosample / Condition:** \`${biosample}\` (\`${locus.condition_curie}\`)`,
    `- **gnomAD Constraint:** pLI = ${locus.gnomad_constraint.pli != null ? locus.gnomad_constraint.pli.toExponential(2) : 'N/A'}, LOEUF = ${locus.gnomad_constraint.oe_lof_upper != null ? locus.gnomad_constraint.oe_lof_upper.toFixed(3) : 'N/A'}`,
    `- **AlphaGenome Atlas Explorer:** ${atlasVariantUrl}`,
    `- **AlphaGenome Track Predictions (REF vs ALT):** ${atlasPredictionsUrl}`,
    '',
  ];

  if (variant?.vep) {
    lines.push(
      '## Ensembl VEP Summary',
      '',
      `- **Most severe consequence:** \`${variant.vep.most_severe_consequence ?? 'N/A'}\``,
      `- **Amino acids:** \`${variant.vep.amino_acids ?? 'non-coding'}\``,
      `- **AlphaMissense:** \`${variant.vep.alphamissense_class ?? 'N/A'}\` (${variant.vep.alphamissense_score ?? 'N/A'})`,
      `- **SIFT:** \`${variant.vep.sift_prediction ?? 'N/A'}\` (${variant.vep.sift_score ?? 'N/A'})`,
      `- **PolyPhen:** \`${variant.vep.polyphen_prediction ?? 'N/A'}\` (${variant.vep.polyphen_score ?? 'N/A'})`,
      `- **Conservation:** ${variant.vep.conservation ?? 'N/A'}`,
      '',
    );
  }

  if (variant?.gnomad) {
    lines.push(
      '## gnomAD Population Frequency',
      '',
      `- **Dataset:** gnomAD v4 ${variant.gnomad.dataset}`,
      `- **Global AF:** ${variant.gnomad.af.toExponential(3)} (AC=${variant.gnomad.ac.toLocaleString()} / AN=${variant.gnomad.an.toLocaleString()}, Hom=${variant.gnomad.homozygotes.toLocaleString()})`,
      '',
    );
  }

  if (motifHits.length > 0) {
    lines.push(
      '## Live JASPAR PWM Motif Delta (REF vs ALT)',
      '',
      '| TF | Matrix ID | Strand | REF k-mer | ALT k-mer | REF Score | ALT Score | Delta | Effect |',
      '| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | --- |',
      ...motifHits.map(
        (h) =>
          `| ${h.name} | \`${h.matrix_id}\` | \`${h.strand}\` | \`${h.ref_kmer}\` | \`${h.alt_kmer}\` | ${h.ref_score} | ${h.alt_score} | ${h.delta_score >= 0 ? '+' : ''}${h.delta_score} | ${h.effect} |`,
      ),
      '',
    );
  }

  const ag = customAnalysis?.alphagenome ?? variant?.alphagenome;
  lines.push(
    '## AlphaGenome 2 & Atlas AVI',
    '',
    ag && (ag.status === 'populated' || ag.status === 'ok')
      ? `- **AVI raw score:** ${ag.avi_raw ?? 'N/A'}${rankText(ag)}\n- **Calibrated quantile:** ${ag.avi_quantile ?? 'N/A'}\n- **Top Modality:** ${ag.top_modality ?? 'N/A'}`
      : `- **Status:** \`${ag?.status ?? 'pending_api_key'}\` — Run \`scripts/curate_alphagenome.py\` or configure \`ALPHAGENOME_API_KEY\` on the FastAPI backend for live predictions.`,
    '',
  );

  return lines.join('\n');
}
