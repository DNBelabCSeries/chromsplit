use crate::{cutsite, fasta::Genome, splitter::Regions, utils::reader};
use anyhow::{ensure, Context, Result};
use std::{
    collections::{HashMap, HashSet},
    io::{BufRead, Write},
};

struct Feature<'a> {
    fields: [&'a str; 9],
    start: usize,
    end: usize,
}
impl<'a> Feature<'a> {
    fn parse(line: &'a str) -> Result<Self> {
        let mut iter = line.split('\t');
        let fields: [&str; 9] = std::array::from_fn(|_| iter.next().unwrap_or_default());
        ensure!(
            iter.next().is_none() && !fields[8].is_empty(),
            "Expected 9 tab-separated annotation fields"
        );
        let start = fields[3].parse()?;
        let end = fields[4].parse()?;
        ensure!(start > 0 && start <= end, "Invalid annotation coordinates");
        Ok(Self { fields, start, end })
    }
    fn region(&self) -> bool {
        self.fields[2].eq_ignore_ascii_case("region")
    }
    fn emit(&self, out: &mut impl Write, name: &str, s: usize, e: usize) -> Result<()> {
        let [_, source, kind, _, _, score, strand, phase, attributes] = self.fields;
        writeln!(
            out,
            "{name}\t{source}\t{kind}\t{s}\t{e}\t{score}\t{strand}\t{phase}\t{attributes}"
        )?;
        Ok(())
    }
}

fn scan(path: &str, mut visit: impl FnMut(&str, Option<Feature>) -> Result<()>) -> Result<()> {
    for (i, line) in reader(path)?.lines().enumerate() {
        let line = line?;
        ensure!(
            line.trim() != "##FASTA",
            "Embedded GFF3 FASTA is unsupported. Supply a separate annotation file"
        );
        let context = || format!("{path}:{}", i + 1);
        let feature = if line.starts_with('#') || line.trim().is_empty() {
            None
        } else {
            Some(Feature::parse(&line).with_context(context)?)
        };
        visit(&line, feature).with_context(context)?;
    }
    Ok(())
}

pub type RegionIds = HashSet<String>;

pub fn load(path: &str) -> Result<(Regions, RegionIds)> {
    let mut regions = RegionIds::new();
    let mut map = Regions::new();
    let mut groups: HashMap<String, HashMap<String, (usize, usize)>> = HashMap::new();
    scan(path, |_, feature| {
        let Some(f) = feature else { return Ok(()) };
        if f.region() {
            if let Some(key) = f.fields[8].split(';').find_map(|v| v.strip_prefix("ID=")) {
                regions.insert(key.to_owned());
            }
            return Ok(());
        }
        let id = f.fields[0];
        let mut grouped = false;
        for attr in f.fields[8].split(';').map(str::trim) {
            let key = if let Some(parents) = attr.strip_prefix("Parent=") {
                if f.fields[2].eq_ignore_ascii_case("gene") {
                    continue;
                }
                parents
            } else if let Some(value) = attr
                .strip_prefix("gene_id")
                .filter(|v| v.starts_with(char::is_whitespace))
            {
                value.trim().trim_matches('"')
            } else {
                continue;
            };
            for parent in key.split(',').filter(|p| !p.is_empty()) {
                let span = groups
                    .entry(id.into())
                    .or_default()
                    .entry(parent.into())
                    .or_insert((f.start, f.end));
                span.0 = span.0.min(f.start);
                span.1 = span.1.max(f.end);
                grouped = true;
            }
        }
        if !grouped {
            map.entry(id.into()).or_default().push((f.start, f.end));
        }
        Ok(())
    })?;
    for (id, group) in groups {
        map.entry(id).or_default().extend(group.into_values());
    }
    for spans in map.values_mut() {
        spans.sort_unstable();
        // Merge overlaps only. Adjacent features can be separated.
        spans.dedup_by(|next, prev| {
            if next.0 <= prev.1 {
                prev.1 = prev.1.max(next.1);
                true
            } else {
                false
            }
        });
    }
    Ok((map, regions))
}

pub fn write(path: &str, g: &Genome, regions: &RegionIds, mut out: impl Write) -> Result<()> {
    let mut skipped = 0usize;
    scan(path, |line, feature| {
        let Some(f) = feature else {
            if let Some(rest) = line.strip_prefix("##sequence-region ") {
                let id = rest
                    .split_whitespace()
                    .next()
                    .context("Missing sequence ID")?;
                if let Some(cuts) = g.cuts.get(id) {
                    for (i, &(s, e)) in cuts.iter().enumerate() {
                        writeln!(
                            out,
                            "##sequence-region {} 1 {}",
                            cutsite::name(id, cuts, i),
                            e - s + 1
                        )?;
                    }
                }
            } else {
                writeln!(out, "{line}")?;
            }
            return Ok(());
        };
        let id = f.fields[0];
        let Some(cuts) = g.cuts.get(id) else {
            skipped += 1;
            return Ok(());
        };
        ensure!(f.end <= g.lengths[id], "Annotation exceeds {id}");
        let first = cuts.partition_point(|&(_, e)| e < f.start);
        if first == cuts.len() || cuts[first].0 > f.end {
            skipped += 1;
            return Ok(());
        }
        for (i, &(s, e)) in cuts.iter().enumerate().skip(first) {
            if s > f.end {
                break;
            }
            ensure!(
                f.region() || (s <= f.start && f.end <= e),
                "Annotation crosses cut on {id}"
            );
            let name = cutsite::name(id, cuts, i);
            let mut fields = f.fields;
            let attrs;
            if cuts.len() > 1
                && !regions.is_empty()
                && (f.region() || fields[8].contains("Parent="))
            {
                attrs = fields[8]
                    .split(';')
                    .map(|v| {
                        if let Some(key) = v.strip_prefix("ID=").filter(|_| f.region()) {
                            format!("ID={key}_{s}_{e}")
                        } else if let Some(parents) = v.strip_prefix("Parent=") {
                            let keys = parents
                                .split(',')
                                .map(|key| {
                                    if regions.contains(key) {
                                        format!("{key}_{s}_{e}")
                                    } else {
                                        key.to_owned()
                                    }
                                })
                                .collect::<Vec<_>>()
                                .join(",");
                            format!("Parent={keys}")
                        } else {
                            v.to_owned()
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(";");
                fields[8] = &attrs;
            }
            Feature { fields, ..f }.emit(
                &mut out,
                &name,
                f.start.max(s) - s + 1,
                f.end.min(e) - s + 1,
            )?;
        }
        Ok(())
    })?;
    if skipped > 0 {
        eprintln!("Skipped {skipped} annotation rows outside selected sequences");
    }
    out.flush()?;
    Ok(())
}
