use crate::{
    splitter::{containing, Regions},
    utils::reader,
};
use anyhow::{ensure, Context, Result};
use std::io::BufRead;

pub fn load(path: &str) -> Result<Regions> {
    let mut map = Regions::new();
    for (i, line) in reader(path)?.lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        let msg = || format!("Invalid cut site at {path}:{}", i + 1);
        ensure!(fields.len() == 3 && !fields[0].is_empty(), "{}", msg());
        let s: usize = fields[1].parse().with_context(msg)?;
        let e: usize = fields[2].parse().with_context(msg)?;
        let list = map.entry(fields[0].into()).or_default();
        ensure!(
            s > 0 && s <= e && list.last().is_none_or(|&(_, last)| last < s),
            "{} (expected sorted, disjoint intervals)",
            msg()
        );
        list.push((s, e));
    }
    ensure!(!map.is_empty(), "Empty cut site file");
    Ok(map)
}

pub fn validate(
    id: &str,
    len: usize,
    cuts: &[(usize, usize)],
    spans: &[(usize, usize)],
) -> Result<()> {
    for &(s, e) in cuts {
        ensure!(e <= len, "{id}:{s}-{e} exceeds sequence length {len}");
        ensure!(
            containing(spans, s - 1).is_none() && containing(spans, e).is_none(),
            "Interval {id}:{s}-{e} cuts through an annotation"
        );
    }
    Ok(())
}

pub fn name(id: &str, cuts: &[(usize, usize)], index: usize) -> String {
    let (s, e) = cuts[index];
    if cuts.len() == 1 {
        id.into()
    } else {
        format!("{id}_{s}_{e}")
    }
}
