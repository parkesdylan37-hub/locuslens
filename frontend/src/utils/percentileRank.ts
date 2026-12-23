/**
 * Percentile rank in [0, 100]: 99.9 means the variant scores above 99.9% of
 * variants. Uses `percentile_rank` when the data carries it, and otherwise
 * derives it from the calibrated quantile, so a calibrated score is never
 * labelled "uncalibrated" just because it predates the `percentile_rank` field.
 */
export const percentileRankOf = (ag: {
  percentile_rank?: number | null;
  avi_quantile?: number | null;
}): number | null => {
  if (ag.percentile_rank != null) return ag.percentile_rank;
  const q = ag.avi_quantile;
  if (q == null || q < 0 || q > 1) return null;
  return Math.round(q * 100 * 10000) / 10000;
};

/**
 * Phrase a percentile rank so both ends read correctly. A rank of 1.2 means
 * the variant scores above only 1.2% of variants; calling that "top 98.8%"
 * would read as strong while meaning the opposite.
 */
export const rankPhrase = (rank: number): string =>
  rank >= 50
    ? `top ${(100 - rank).toFixed(2)}% of SNVs`
    : `bottom ${rank.toFixed(2)}% of SNVs`;

/** `rankPhrase` with a capital first letter, for a standalone label. */
export const describeRank = (rank: number): string => {
  const phrase = rankPhrase(rank);
  return phrase.charAt(0).toUpperCase() + phrase.slice(1);
};
