use crate::args::Args;
use anyhow::{ensure, Result};
use std::collections::HashMap;

// Coordinates are 1-based inclusive. A cut p is AFTER base p.
pub type Regions = HashMap<String, Vec<(usize, usize)>>;

pub fn containing(spans: &[(usize, usize)], p: usize) -> Option<(usize, usize)> {
    spans
        .get(spans.partition_point(|&(_, end)| end <= p))
        .copied()
        .filter(|&(s, _)| s <= p)
}

pub fn plan(
    id: &str,
    len: usize,
    gaps: &[usize],
    spans: &[(usize, usize)],
    a: &Args,
) -> Result<Vec<(usize, usize)>> {
    let mut out = Vec::new();
    let mut pos = 0;
    while len - pos > a.max_length {
        let lo = pos + a.min_length;
        let target = pos + a.max_length;
        let hi = target.saturating_add(a.max_length / 10).min(len);
        let gap = gaps[gaps.partition_point(|&p| p < lo)..]
            .iter()
            .copied()
            .take_while(|&p| p <= target)
            .find(|&p| containing(spans, p).is_none());
        // Overlapping spans are merged, so both outside edges are safe.
        let cut = gap.unwrap_or_else(|| match containing(spans, target) {
            None => target,
            Some((s, _)) if s > lo => s - 1,
            Some((_, e)) => e,
        });
        ensure!((lo..=hi).contains(&cut),"No safe cut on {id} after base {pos} in {lo}..={hi}. Increase --max_length or reduce --min_length");
        out.push((pos + 1, cut));
        pos = cut;
    }
    if pos < len {
        out.push((pos + 1, len));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cut_after_base_respects_closed_annotation_boundaries() {
        let spans = [(2, 5), (6, 9), (12, 12)];
        for p in 0..=13 {
            assert_eq!(
                containing(&spans, p),
                spans.iter().copied().find(|&(s, e)| s <= p && p < e)
            );
        }
    }
    #[test]
    fn all_small_windows_progress_and_preserve_sequence() {
        for max in 2..=24 {
            for min in 1..max {
                let a = Args {
                    fa: String::new(),
                    gtf: None,
                    prefix: String::new(),
                    num_n: 1,
                    min_length: min,
                    max_length: max,
                    cut_site: None,
                };
                for len in 1..=60 {
                    let gaps: Vec<_> = (0..len).step_by(3).collect();
                    let cuts = plan("c", len, &gaps, &[], &a).unwrap();
                    let mut end = 0;
                    for (s, e) in cuts {
                        assert_eq!(s, end + 1);
                        assert!(e > end && e - end <= max);
                        assert!(e == len || e - end >= min);
                        end = e;
                    }
                    assert_eq!(end, len);
                }
            }
        }
    }
}
