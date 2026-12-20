mod annotation;
mod args;
mod cutsite;
mod fasta;
mod splitter;
mod utils;

use anyhow::{ensure, Result};
use args::Args;
use clap::Parser;
use std::io::BufWriter;
use utils::Output;

fn main() -> Result<()> {
    let a = Args::parse();
    ensure!(
        a.min_length > 0 && a.max_length > a.min_length && a.num_n > 0,
        "Require 0 < min_length < max_length and Ns > 0"
    );
    let mut inputs = vec![a.fa.as_str()];
    inputs.extend(a.gtf.as_deref());
    inputs.extend(a.cut_site.as_deref());
    let mut fa = Output::new(format!("{}.fa", a.prefix), &inputs)?;
    let mut tsv = Output::new(format!("{}.cutsite.tsv", a.prefix), &inputs)?;
    let mut annotation = None;
    let mut spans = splitter::Regions::new();
    let mut regions = annotation::RegionIds::new();
    if let Some(path) = &a.gtf {
        let lower = path.to_ascii_lowercase();
        let ext = lower
            .strip_suffix(".gz")
            .unwrap_or(&lower)
            .rsplit('.')
            .next()
            .unwrap_or_default();
        ensure!(
            matches!(ext, "gtf" | "gff" | "gff3"),
            "Expected GTF, GFF or GFF3, optionally gzip compressed"
        );
        annotation = Some(Output::new(format!("{}.{ext}", a.prefix), &inputs)?);
        (spans, regions) = annotation::load(path)?;
    }
    let genome = fasta::plan(&a, &spans)?;
    drop(spans);
    if let (Some(path), Some(output)) = (&a.gtf, &mut annotation) {
        annotation::write(path, &genome, &regions, BufWriter::new(&mut output.file))?;
    }
    fasta::write(
        &a.fa,
        &genome,
        BufWriter::new(&mut fa.file),
        BufWriter::new(&mut tsv.file),
    )?;
    fa.publish()?;
    tsv.publish()?;
    if let Some(output) = annotation {
        output.publish()?;
    }
    Ok(())
}
