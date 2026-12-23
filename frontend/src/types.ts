export interface Exon {
  id: string;
  exon_number: number;
  start: number;
  end: number;
  length: number;
}

export interface GeneStructure {
  transcript_id: string;
  display_name?: string;
  biotype: string;
  chromosome: string;
  start: number;
  end: number;
  strand: '+' | '-';
  protein_id?: string | null;
  protein_length?: number | null;
  cds_start?: number | null;
  cds_end?: number | null;
  exons: Exon[];
}

export interface CcreElement {
  accession: string;
  group: string;
  chromosome: string;
  start: number;
  end: number;
  dnase_z: number;
  atac_z: number;
  h3k4me3_z: number;
  h3k27ac_z: number;
  ctcf_z: number;
}

export interface ConservationPoint {
  pos: number;
  phylop: number;
  phastcons: number;
}

export interface GnomadPopulation {
  population: string;
  ac: number;
  an: number;
  af: number;
}

export interface GnomadFreq {
  variant_id: string;
  dataset: string;
  ac: number;
  an: number;
  af: number;
  homozygotes: number;
  popmax_faf95?: number | null;
  popmax_population?: string | null;
  populations: GnomadPopulation[];
}

export interface VepSummary {
  most_severe_consequence?: string | null;
  transcript_id?: string | null;
  gene_symbol?: string | null;
  consequence_terms: string[];
  amino_acids?: string | null;
  sift_prediction?: string | null;
  sift_score?: number | null;
  polyphen_prediction?: string | null;
  polyphen_score?: number | null;
  alphamissense_class?: string | null;
  alphamissense_score?: number | null;
  conservation?: number | null;
  dosage_haplo?: number | null;
  dosage_triplo?: number | null;
  loeuf?: number | null;
}

export interface AlphaGenomeFeature {
  modality: string;
  importance: number;
}

export interface AlphaGenomeV2Score {
  output_type: string;
  raw_score: number;
  gene_name?: string;
  track_name?: string;
  imputation_mode?: string;
}

export interface AlphaGenomeResult {
  status:
    | 'populated'
    | 'ok'
    | 'pending_api_key'
    | 'missing_api_key'
    | 'missing_sdk'
    | 'empty_response'
    | 'error';
  model?: string;
  condition?: string | null;
  message?: string;
  /** Calibrated quantile in [0,1] from the Atlas 'quantiles' layer. */
  avi_quantile?: number | null;
  avi_raw?: number | null;
  top_percentile?: number | null;
  /** Percentile rank in [0,100]: 99.9 = scores above 99.9% of variants. */
  percentile_rank?: number | null;
  top_modality?: string | null;
  features: AlphaGenomeFeature[];
  v2_scores?: AlphaGenomeV2Score[];
  research_use_only?: boolean;
  terms_url?: string;
  register_url?: string;
  /** Scorer names the Atlas service actually returned, for diagnostics. */
  scorers_returned?: string[];
}

export interface FeaturedVariant {
  id: string;
  rsid?: string | null;
  label: string;
  role: string;
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  clinical_note: string;
  modalities: string[];
  focus_tf?: string | null;
  gnomad?: GnomadFreq | null;
  vep?: VepSummary | null;
  alphagenome: AlphaGenomeResult;
}

export interface GtexTissue {
  tissue: string;
  ontology_id: string;
  median_tpm: number;
  dataset_id: string;
}

export interface ClinVarRecord {
  variant_id: string;
  title: string;
  clinical_significance: string;
  review_status: string;
  last_evaluated?: string | null;
  variation_type: string;
  molecular_consequences: string[];
  phenotypes: string[];
}

export interface GnomadConstraint {
  pli?: number | null;
  oe_lof?: number | null;
  oe_lof_upper?: number | null;
  oe_mis?: number | null;
  oe_mis_upper?: number | null;
}

export interface LocusDocument {
  symbol: string;
  title: string;
  category: string;
  tagline: string;
  assembly: string;
  gene_id: string;
  description: string;
  default_biosample: string;
  condition_curie: string;
  window: {
    chromosome: string;
    start: number;
    end: number;
  };
  structure: GeneStructure;
  gnomad_constraint: GnomadConstraint;
  gtex_tissues: GtexTissue[];
  ccres: CcreElement[];
  sequence_window: {
    chromosome: string;
    start: number;
    end: number;
    label: string;
    sequence: string;
    conservation: ConservationPoint[];
  };
  clinvar_variants: ClinVarRecord[];
  featured_variants: FeaturedVariant[];
  recommended_motifs: string[];
  provenance: {
    generated_at: string;
    sources: string[];
    alphagenome_populated: boolean;
    research_use_only: boolean;
  };
}

export interface LocusIndexItem {
  symbol: string;
  title: string;
  category: string;
  tagline: string;
  chromosome: string;
  start: number;
  end: number;
  default_biosample: string;
  variant_count: number;
  ccre_count: number;
  loeuf?: number | null;
  alphagenome_populated: boolean;
}

export interface LocusIndex {
  generated_at: string;
  assembly: string;
  loci: LocusIndexItem[];
}

export interface JasparMotif {
  matrix_id: string;
  name: string;
  length: number;
  consensus: string;
  pfm: Record<string, number[]>;
  pwm: Record<string, number[]>;
  information_content: number[];
}

export interface MotifScanHit {
  matrix_id: string;
  name: string;
  consensus: string;
  strand: '+' | '-';
  window_start: number;
  window_end: number;
  ref_kmer: string;
  alt_kmer: string;
  ref_score: number;
  alt_score: number;
  delta_score: number;
  effect: 'disrupted' | 'created_or_enhanced' | 'neutral';
}

export interface DynamicVariantAnalysis {
  variant: string;
  biosample: string;
  interval: string;
  atlas_urls: {
    variant: string;
    locus: string;
    track_predictions: string;
  };
  ref_check?: {
    observed_ref: string;
    expected_ref: string;
    ref_match: boolean;
    context_sequence: string;
    context_start: number;
  } | null;
  alphagenome: AlphaGenomeResult;
  source: 'live_api' | 'client_only';
}

export interface BackendHealth {
  status: string;
  alphagenome_key_configured: boolean;
  alphagenome_sdk_installed: boolean;
  showcase_loci: string[];
}
