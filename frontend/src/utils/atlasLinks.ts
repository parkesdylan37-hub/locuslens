const ATLAS_BASE = 'https://deepmind.google.com/science/alphagenome/atlas';
const ATLAS_PREDICTIONS_BASE = `${ATLAS_BASE}/track-predictions`;

const MODALITY_FILTER_MAP: Record<string, string> = {
  RNA_SEQ: 'RNA-seq',
  DNASE: 'DNase',
  ATAC: 'ATAC-seq',
  CAGE: 'CAGE',
  SPLICE_JUNCTIONS: 'Splice junctions',
  SPLICE_SITES: 'Splice sites',
  SPLICE_SITE_USAGE: 'Splice site usage',
};

function normalizeModalities(modalities?: string[]): string[] {
  const mods = Array.from(
    new Set((modalities && modalities.length ? modalities : ['RNA_SEQ', 'DNASE', 'CHIP_TF']).map((m) => m.toUpperCase())),
  );
  // Mandatory co-plotting rule: always pair RNA_SEQ with splicing modalities.
  if (mods.some((m) => m.startsWith('SPLICE')) && !mods.includes('RNA_SEQ')) {
    mods.unshift('RNA_SEQ');
  }
  return mods;
}

export function buildVariantAtlasUrl(opts: {
  variant: string;
  biosample?: string;
  modalities?: string[];
  focusTf?: string | null;
  interval?: string;
}): string {
  const mods = normalizeModalities(opts.modalities);
  const biosample = opts.biosample || 'K562';
  const filters = [`BIOSAMPLE_NAME:${biosample}`];
  for (const m of mods) {
    if (MODALITY_FILTER_MAP[m]) {
      filters.push(`SCORER_MODALITY:${MODALITY_FILTER_MAP[m]}`);
    }
  }
  if (opts.focusTf && mods.includes('CHIP_TF')) {
    filters.push(`ASSAY_TRANSCRIPTOR_FACTOR:${opts.focusTf}`);
  }
  const lItems = ['avi', ...mods.map((m) => `section:${m}`)];
  const params = new URLSearchParams({
    q: opts.variant,
    m: 'variant',
    f: filters.join(','),
    lItems: lItems.join(','),
  });
  if (opts.interval) {
    params.set('i', opts.interval);
  }
  return `${ATLAS_BASE}?${params.toString()}`;
}

export function buildLocusAtlasUrl(opts: {
  interval: string;
  biosample?: string;
  modalities?: string[];
  focusTf?: string | null;
}): string {
  const mods = normalizeModalities(opts.modalities);
  const biosample = opts.biosample || 'K562';
  const filters = [`BIOSAMPLE_NAME:${biosample}`];
  for (const m of mods) {
    if (MODALITY_FILTER_MAP[m]) {
      filters.push(`SCORER_MODALITY:${MODALITY_FILTER_MAP[m]}`);
    }
  }
  if (opts.focusTf && mods.includes('CHIP_TF')) {
    filters.push(`ASSAY_TRANSCRIPTOR_FACTOR:${opts.focusTf}`);
  }
  const lItems = ['avi', ...mods.map((m) => `section:${m}`)];
  const params = new URLSearchParams({
    q: opts.interval,
    m: 'locus',
    f: filters.join(','),
    lItems: lItems.join(','),
  });
  return `${ATLAS_BASE}?${params.toString()}`;
}

export function buildTrackPredictionsUrl(opts: {
  variant: string;
  interval: string;
  activeModality?: string;
  legendTitle?: string;
}): string {
  const params = new URLSearchParams({
    q: opts.variant,
    i: opts.interval,
    md: (opts.activeModality || 'RNA_SEQ').toUpperCase(),
  });
  if (opts.legendTitle) {
    params.set('tpLegendTitle', opts.legendTitle);
  }
  return `${ATLAS_PREDICTIONS_BASE}?${params.toString()}`;
}
