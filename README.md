# ChromSplit

ChromSplit splits a FASTA into shorter sequences, records the original coordinates and optionally remaps GTF or GFF annotations.

## Build and run

Use a recent stable Rust toolchain (tested with Rust 1.92).

```sh
cargo build --release --locked
./target/release/chromsplit -f genome.fa -o split
./target/release/chromsplit -f genome.fa.gz -g genes.gtf.gz -o annotated \
    --min_length 100000000 --max_length 250000000 --Ns 10
./target/release/chromsplit -f genome.fa --cut_site split.cutsite.tsv -o replay
```

Use regular files and keep inputs unchanged during processing. All input types accept gzip via the .gz suffix. Outputs are uncompressed.

| Option | Meaning | Default |
| --- | --- | --- |
| -f, --fasta | FASTA with unique IDs (first token after >) | required |
| -o, --prefix | Output path prefix in an existing directory | required |
| -g, --gtf | Nine-column .gtf, .gff or .gff3 | optional |
| --min_length | Minimum non-final fragment length in bp | 300000000 |
| --max_length | Target maximum in bp, with up to 10% extra for annotations | 500000000 |
| --Ns | Minimum run of consecutive N or n bases | 10 |
| --cut_site | Use explicit intervals instead of automatic splitting | optional |

Lengths and the N threshold must be positive. The maximum must exceed the minimum.

## Automatic splitting

1. Keep the remainder intact when it fits the target maximum. The final fragment may be shorter than the minimum.
2. Prefer the start of the first qualifying N run in the allowed window. Keep the run in the next fragment. No bases are removed.
3. Otherwise cut after the target base. If this would split a protected span, try the boundary before the span, then its end within the 10% allowance. Boundaries between adjacent features are valid.
4. Fail with the sequence ID and current window if no candidate fits. The search is greedy and does not reconsider earlier cuts. Adjust length limits or supply a custom interval file if needed.

Protected spans include non-region annotation rows and the combined extent of rows sharing a GTF gene_id or GFF Parent on a sequence. Gene rows are protected individually in GFF. Overlapping spans are merged. Without grouping attributes or explicit gene rows, protection covers individual features only. Chromosome names must match the FASTA exactly. Check the skipped-row count for missing sequences.

## Outputs and custom intervals

- PREFIX.fa wraps sequences at 60 bases. A single interval keeps its original ID. Multiple intervals use ID_start_end.
- PREFIX.cutsite.tsv contains three tab-separated columns without a header. Coordinates are 1-based and inclusive.
- PREFIX.gtf, PREFIX.gff or PREFIX.gff3 uses fragment IDs and local coordinates. Sequence-region directives and region rows are adjusted. Embedded GFF3 FASTA is rejected. This is a coordinate remapper and does not validate the full GFF feature graph or translate arbitrary attributes containing coordinates.

Example TSV for two fragments of a 30 bp sequence:

```text
chr1	1	12
chr1	13	30
```

Custom intervals must be sorted per sequence, disjoint, within bounds and compatible with protected spans. Blank lines and lines starting with # are ignored. Partial extraction is supported. Gaps and unlisted sequences are omitted along with annotations outside the selection. Reuse a full generated TSV to reproduce all fragments.

Existing regular outputs are replaced on success. Input/output conflicts and output symlinks are rejected. Temporary files are created beside the destination and flushed before publication. Each rename is atomic individually. A filesystem failure during publication can leave a mix of old and new files. Use a fresh prefix for each run when keeping earlier results.

## Implementation and verification

The first FASTA pass collects lengths and N-run positions for the current sequence. The second streams bases into fragments. Both passes use bounded read buffers even for unwrapped sequences. Memory also depends on annotation groups, merged spans, the largest list of N runs, headers, sequence IDs and output intervals. Gzip inputs are decompressed on each pass. Sorted spans and cut lists support binary search for protected boundaries and annotation mapping.

```sh
cargo fmt --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
cargo build --release --locked
python3 scripts/benchmark.py --mib 256
```

The benchmark uses Python 3 on macOS or Linux. It generates one unwrapped chromosome without annotations or N runs, checks interval coverage and reports elapsed time and peak process RSS. Use representative annotations and gap frequencies when estimating memory for a real assembly.
