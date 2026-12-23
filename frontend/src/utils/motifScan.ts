import type { JasparMotif, MotifScanHit } from '../types';

const COMPLEMENT: Record<string, string> = {
  A: 'T',
  C: 'G',
  G: 'C',
  T: 'A',
  N: 'N',
};

export function reverseComplement(seq: string): string {
  return seq
    .toUpperCase()
    .split('')
    .reverse()
    .map((b) => COMPLEMENT[b] ?? 'N')
    .join('');
}

function scoreKmer(kmer: string, pwm: Record<string, number[]>): number {
  let score = 0;
  for (let i = 0; i < kmer.length; i++) {
    const col = pwm[kmer[i]];
    if (col && i < col.length) {
      score += col[i];
    }
  }
  return score;
}

export function scanVariantMotifsClient(
  sequence: string,
  seqStart: number,
  mutPos: number,
  altBase: string,
  motifs: Record<string, JasparMotif>,
  motifIds?: string[],
): MotifScanHit[] {
  const seq = sequence.toUpperCase();
  const offset = mutPos - seqStart;
  if (offset < 0 || offset >= seq.length) return [];

  const alt = altBase.toUpperCase();
  const altSeq = seq.slice(0, offset) + alt + seq.slice(offset + 1);
  const selectedIds = motifIds && motifIds.length ? motifIds : Object.keys(motifs);

  const hits: MotifScanHit[] = [];

  for (const id of selectedIds) {
    const motif = motifs[id];
    if (!motif) continue;
    const w = motif.length;
    const lo = Math.max(0, offset - w + 1);
    const hi = Math.min(seq.length - w, offset);
    let best: MotifScanHit | null = null;

    for (let s = lo; s <= hi; s++) {
      const refK = seq.slice(s, s + w);
      const altK = altSeq.slice(s, s + w);
      const candidates: Array<['+' | '-', string, string]> = [
        ['+', refK, altK],
        ['-', reverseComplement(refK), reverseComplement(altK)],
      ];
      for (const [strand, rk, ak] of candidates) {
        const refScore = scoreKmer(rk, motif.pwm);
        const altScore = scoreKmer(ak, motif.pwm);
        const delta = altScore - refScore;
        if (!best || Math.abs(delta) > Math.abs(best.delta_score)) {
          best = {
            matrix_id: motif.matrix_id,
            name: motif.name,
            consensus: motif.consensus,
            strand,
            window_start: seqStart + s,
            window_end: seqStart + s + w - 1,
            ref_kmer: rk,
            alt_kmer: ak,
            ref_score: Number(refScore.toFixed(3)),
            alt_score: Number(altScore.toFixed(3)),
            delta_score: Number(delta.toFixed(3)),
            effect:
              delta <= -1.0
                ? 'disrupted'
                : delta >= 1.0
                  ? 'created_or_enhanced'
                  : 'neutral',
          };
        }
      }
    }
    if (best) hits.push(best);
  }

  return hits.sort((a, b) => Math.abs(b.delta_score) - Math.abs(a.delta_score));
}

export function scanBestBaselineSites(
  sequence: string,
  seqStart: number,
  motifs: Record<string, JasparMotif>,
  motifIds: string[],
  minScore = 6.0,
): Array<{ matrix_id: string; name: string; start: number; end: number; strand: '+' | '-'; score: number; kmer: string }> {
  const seq = sequence.toUpperCase();
  const found: Array<{ matrix_id: string; name: string; start: number; end: number; strand: '+' | '-'; score: number; kmer: string }> = [];

  for (const id of motifIds) {
    const motif = motifs[id];
    if (!motif) continue;
    const w = motif.length;
    for (let s = 0; s <= seq.length - w; s++) {
      const kPlus = seq.slice(s, s + w);
      const scorePlus = scoreKmer(kPlus, motif.pwm);
      if (scorePlus >= minScore) {
        found.push({
          matrix_id: motif.matrix_id,
          name: motif.name,
          start: seqStart + s,
          end: seqStart + s + w - 1,
          strand: '+',
          score: Number(scorePlus.toFixed(2)),
          kmer: kPlus,
        });
      }
      const kMinus = reverseComplement(kPlus);
      const scoreMinus = scoreKmer(kMinus, motif.pwm);
      if (scoreMinus >= minScore) {
        found.push({
          matrix_id: motif.matrix_id,
          name: motif.name,
          start: seqStart + s,
          end: seqStart + s + w - 1,
          strand: '-',
          score: Number(scoreMinus.toFixed(2)),
          kmer: kMinus,
        });
      }
    }
  }
  return found.sort((a, b) => b.score - a.score).slice(0, 14);
}
