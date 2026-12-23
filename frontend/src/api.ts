import type {
  BackendHealth,
  DynamicVariantAnalysis,
  JasparMotif,
  LocusDocument,
  LocusIndex,
} from './types';
import { buildLocusAtlasUrl, buildTrackPredictionsUrl, buildVariantAtlasUrl } from './utils/atlasLinks';

const API_BASE = import.meta.env.VITE_API_BASE || '';

async function tryFetchJson<T>(url: string, init?: RequestInit): Promise<T | null> {
  try {
    const resp = await fetch(url, init);
    if (!resp.ok) return null;
    return (await resp.json()) as T;
  } catch {
    return null;
  }
}

export async function fetchBackendHealth(): Promise<BackendHealth | null> {
  return tryFetchJson<BackendHealth>(`${API_BASE}/api/health`);
}

export async function fetchLocusIndex(): Promise<LocusIndex> {
  const live = await tryFetchJson<LocusIndex>(`${API_BASE}/api/loci`);
  if (live) return live;
  const fallback = await fetch('./data/index.json');
  if (!fallback.ok) throw new Error('Failed to load showcase locus index');
  return (await fallback.json()) as LocusIndex;
}

export async function fetchLocus(symbol: string): Promise<LocusDocument> {
  const sym = symbol.toUpperCase();
  const live = await tryFetchJson<LocusDocument>(`${API_BASE}/api/loci/${sym}`);
  if (live) return live;
  const fallback = await fetch(`./data/locus_${sym}.json`);
  if (!fallback.ok) throw new Error(`Failed to load locus ${sym}`);
  return (await fallback.json()) as LocusDocument;
}

export async function fetchMotifs(): Promise<Record<string, JasparMotif>> {
  const live = await tryFetchJson<Record<string, JasparMotif>>(`${API_BASE}/api/motifs`);
  if (live) return live;
  const fallback = await fetch('./data/motifs.json');
  if (!fallback.ok) return {};
  return (await fallback.json()) as Record<string, JasparMotif>;
}

export function parseVariantString(raw: string): { chrom: string; pos: number; ref: string; alt: string; normalized: string } | null {
  const trimmed = raw.trim().replace(/\s+/g, '');
  const match = trimmed.match(/^(chr)?([0-9XYM]+):(\d+):([ACGTNacgtn]+)>([ACGTNacgtn]+)$/);
  if (!match) return null;
  const chrom = `chr${match[2].toUpperCase()}`;
  const pos = Number(match[3]);
  const ref = match[4].toUpperCase();
  const alt = match[5].toUpperCase();
  if (!Number.isInteger(pos) || pos < 1) return null;
  return { chrom, pos, ref, alt, normalized: `${chrom}:${pos}:${ref}>${alt}` };
}

export async function analyzeVariantDynamic(opts: {
  variant: string;
  biosample: string;
  conditionCurie?: string | null;
  gene?: string;
  modalities: string[];
  focusTf?: string | null;
}): Promise<DynamicVariantAnalysis> {
  const parsed = parseVariantString(opts.variant);
  if (!parsed) {
    throw new Error('Use 1-based GRCh38 format: chr:pos:ref>alt (for example chr2:60490908:T>G)');
  }

  const live = await tryFetchJson<Omit<DynamicVariantAnalysis, 'source'>>(`${API_BASE}/api/analyze/variant`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({
      variant: parsed.normalized,
      biosample: opts.biosample,
      condition_curie: opts.conditionCurie || null,
      gene: opts.gene || null,
      modalities: opts.modalities,
      focus_tf: opts.focusTf || null,
    }),
  });

  if (live) {
    return { ...live, source: 'live_api' };
  }

  const interval = `${parsed.chrom}:${Math.max(1, parsed.pos - 2500)}-${parsed.pos + 2500}`;
  const activeMd = opts.modalities.some((m) => m.toUpperCase().startsWith('SPLICE')) ? 'SPLICE_JUNCTIONS' : 'RNA_SEQ';
  return {
    variant: parsed.normalized,
    biosample: opts.biosample,
    interval,
    atlas_urls: {
      variant: buildVariantAtlasUrl({
        variant: parsed.normalized,
        biosample: opts.biosample,
        modalities: opts.modalities,
        focusTf: opts.focusTf,
        interval,
      }),
      locus: buildLocusAtlasUrl({
        interval,
        biosample: opts.biosample,
        modalities: opts.modalities,
        focusTf: opts.focusTf,
      }),
      track_predictions: buildTrackPredictionsUrl({
        variant: parsed.normalized,
        interval,
        activeModality: activeMd,
        legendTitle: `${opts.gene || parsed.normalized} (${opts.biosample})`,
      }),
    },
    ref_check: null,
    alphagenome: {
      status: 'pending_api_key',
      message:
        'Static showcase mode active. Run the FastAPI backend with ALPHAGENOME_API_KEY for live AlphaGenome 2 scoring, or open this exact variant directly on AlphaGenome Atlas.',
      features: [],
      research_use_only: true,
      register_url: 'https://alphagenome.google/api',
      terms_url: 'https://alphagenome.google/terms',
    },
    source: 'client_only',
  };
}
