use crate::{
    args::Args,
    cutsite,
    splitter::{self, Regions},
    utils::reader,
};
use anyhow::{ensure, Context, Result};
use std::{
    collections::{HashMap, HashSet},
    io::{BufRead, Write},
};

enum Event<'a> {
    Bases(&'a [u8]),
    End,
}

// Only headers are assembled across buffer boundaries, even for unwrapped FASTA.
fn scan(path: &str, mut visit: impl FnMut(&str, usize, Event) -> Result<()>) -> Result<()> {
    let mut input = reader(path)?;
    let mut id = String::new();
    let mut header = Vec::new();
    let mut line_start = true;
    let mut offset = 0;
    loop {
        let buf = input.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let size = buf.len();
        for chunk in buf.split_inclusive(|&b| b == b'\n') {
            if !header.is_empty() || (line_start && chunk[0] == b'>') {
                header.extend_from_slice(chunk);
                if chunk.ends_with(b"\n") {
                    if !id.is_empty() {
                        visit(&id, offset, Event::End)?;
                    }
                    id = std::str::from_utf8(&header[1..])?
                        .split_whitespace()
                        .next()
                        .context("Empty FASTA ID")?
                        .into();
                    header.clear();
                    offset = 0;
                }
            } else {
                let bases = chunk.trim_ascii();
                if !bases.is_empty() {
                    ensure!(
                        !id.is_empty() && bases.iter().all(u8::is_ascii_graphic),
                        "Invalid FASTA near {id}:{offset}"
                    );
                    visit(&id, offset, Event::Bases(bases))?;
                    offset += bases.len();
                }
            }
            line_start = chunk.ends_with(b"\n");
        }
        input.consume(size);
    }
    ensure!(
        header.is_empty() && !id.is_empty(),
        "Empty FASTA or incomplete header"
    );
    visit(&id, offset, Event::End)
}

pub struct Genome {
    pub cuts: Regions,
    pub lengths: HashMap<String, usize>,
}

pub fn plan(a: &Args, genes: &Regions) -> Result<Genome> {
    let mut custom = a.cut_site.as_deref().map(cutsite::load).transpose()?;
    let mut cuts = Regions::new();
    let mut lengths = HashMap::new();
    let mut names = HashSet::new();
    let mut gaps = Vec::new();
    let mut run = 0;
    scan(&a.fa, |id, offset, event| {
        match event {
            Event::Bases(bases) if custom.is_none() => {
                for (i, &b) in bases.iter().enumerate() {
                    if b.eq_ignore_ascii_case(&b'N') {
                        run += 1;
                        if run == a.num_n {
                            gaps.push(offset + i + 1 - run);
                        }
                    } else {
                        run = 0;
                    }
                }
            }
            Event::Bases(_) => (),
            Event::End => {
                ensure!(
                    offset > 0 && lengths.insert(id.to_owned(), offset).is_none(),
                    "Empty or duplicate sequence {id}"
                );
                let spans = genes.get(id).map_or(&[][..], Vec::as_slice);
                ensure!(
                    spans.last().is_none_or(|&(_, e)| e <= offset),
                    "Annotation exceeds length of {id}"
                );
                let intervals = if let Some(map) = &mut custom {
                    let Some(v) = map.remove(id) else {
                        eprintln!("Skipping {id}: no custom intervals");
                        return Ok(());
                    };
                    cutsite::validate(id, offset, &v, spans)?;
                    v
                } else {
                    splitter::plan(id, offset, &gaps, spans, a)?
                };
                for i in 0..intervals.len() {
                    ensure!(
                        names.insert(cutsite::name(id, &intervals, i)),
                        "Duplicate output ID for {id}"
                    );
                }
                cuts.insert(id.into(), intervals);
                gaps.clear();
                run = 0;
            }
        }
        Ok(())
    })?;
    if let Some(map) = custom {
        ensure!(
            map.is_empty(),
            "Unknown cut site chromosomes: {:?}",
            map.keys()
        );
    }
    Ok(Genome { cuts, lengths })
}

pub fn write(path: &str, g: &Genome, mut fa: impl Write, mut tsv: impl Write) -> Result<()> {
    let mut index = 0;
    let mut column = 0;
    let mut seen = HashSet::new();
    scan(path, |id, offset, event| {
        let cuts = g.cuts.get(id).map_or(&[][..], Vec::as_slice);
        match event {
            Event::End => {
                ensure!(
                    index == cuts.len()
                        && g.lengths.get(id) == Some(&offset)
                        && seen.insert(id.to_owned()),
                    "FASTA changed during processing: {id}"
                );
                index = 0;
            }
            Event::Bases(bases) => {
                let limit = offset + bases.len();
                while let Some(&(s, e)) = cuts.get(index) {
                    if s > limit {
                        break;
                    }
                    if s > offset {
                        writeln!(fa, ">{}", cutsite::name(id, cuts, index))?;
                        writeln!(tsv, "{id}\t{s}\t{e}")?;
                    }
                    let mut data = &bases[(s - 1).saturating_sub(offset)..e.min(limit) - offset];
                    while !data.is_empty() {
                        let n = data.len().min(60 - column);
                        fa.write_all(&data[..n])?;
                        column += n;
                        data = &data[n..];
                        if column == 60 {
                            fa.write_all(b"\n")?;
                            column = 0;
                        }
                    }
                    if e > limit {
                        break;
                    }
                    if column > 0 {
                        fa.write_all(b"\n")?;
                        column = 0;
                    }
                    index += 1;
                }
            }
        }
        Ok(())
    })?;
    ensure!(
        seen.len() == g.lengths.len(),
        "FASTA changed during processing"
    );
    fa.flush()?;
    tsv.flush()?;
    Ok(())
}
