use clap::Parser;

#[derive(Parser, Debug)]
#[command(
    author,
    version,
    about = "Split large genome sequences into smaller fragments at N-stretches or intergenic regions",
    long_about = "Split a FASTA at N runs or safe annotation boundaries. Inputs may be gzip compressed (.gz). Outputs are plain FASTA, a 1-based inclusive TSV and optionally remapped annotations. Automatic splitting fails if no safe cut fits the current window."
)]
pub struct Args {
    /// Input genome sequence file in FASTA format
    #[arg(short = 'f', long = "fasta")]
    pub fa: String,

    /// Optional GTF/GFF annotation file for the genome
    #[arg(short = 'g', long = "gtf")]
    pub gtf: Option<String>,

    /// Prefix for output files (.fa and .cutsite.tsv will be appended)
    #[arg(short = 'o', long = "prefix")]
    pub prefix: String,

    /// Minimum length of consecutive N bases to be used as a split separator
    #[arg(long = "Ns", default_value = "10")]
    pub num_n: usize,

    /// Minimum length of non-final fragments (in base pairs)
    #[arg(long = "min_length", default_value = "300000000")]
    pub min_length: usize,

    /// Target maximum length of output scaffold fragments (up to 10% extra to preserve annotations) (in base pairs)
    #[arg(long = "max_length", default_value = "500000000")]
    pub max_length: usize,

    /// Optional cut site file containing predefined split positions
    #[arg(long = "cut_site")]
    pub cut_site: Option<String>,
}
