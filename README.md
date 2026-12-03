# partition16s

Assign 16S rRNA fragments to V1–V9 cores using *E. coli* J01859.1 coordinates, or extract the V4 core from each ASV (amplicon sequence variant). Both commands are included in the local **0.3.4** release candidate.

| Command | Purpose | What `-o` names |
| --- | --- | --- |
| `partition16s` | Determine which cores each sequence covers | A TSV file, optionally gzip-compressed |
| `extractv4` | Extract the ASV bases in the V4 core | A **new directory** containing two FASTA files, a QC table and a log |

Both accept raw FASTA with `-r` or an existing SILVA alignment with `--aligned`. You can run either command directly on the FASTA, including when extracting V4 without first running the region caller.

[Installation](#installation) · [Quick start](#quick-start) · [Raw FASTA and SINA](#raw-fasta-and-sina) · [Input format](#input-format) · [Command options](#command-options) · [Region TSV](#region-assignment-output) · [V4 outputs](#v4-extraction-output) · [Troubleshooting](#troubleshooting)

## Installation

The commands below use Linux or WSL Bash. Start in the project root, the directory containing `pyproject.toml`. With WSL, a Windows drive such as `D:\` is normally available at `/mnt/d/`.

| Dependency | Version or source | Used for |
| --- | --- | --- |
| Python | 3.10 or later | Both commands |
| `rich`, `rich-argparse` | ≥13 and ≥1.4 respectively | Terminal output and formatted help. pip installs these with the package. |
| `setuptools`, `wheel` | setuptools ≥65.6.3, wheel | Source builds. pip normally provisions the build environment. |
| SINA | Historical reference runs used 1.7.2 | Aligning raw FASTA only |
| SILVA SSURef NR99 **138.2 opt** | Exact ARB filename below | Raw alignment. The small coordinate and core-definition tables for prealigned input ship in the Python package. |

### Install from the project root

```bash
python3 --version
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
partition16s --version
extractv4 --version
python -m pip check
```

Both version commands should report `0.3.4`. In a new terminal, activate the same environment again. If you already use a Python ≥3.10 Conda environment, run the pip installation inside that environment. The public PyPI release is pending. Use this checkout or one of the local distribution files.

### Install a distribution or work offline

With the environment active, choose one installation source:

```bash
# Prebuilt wheel
python -m pip install ./dist/partition16s-0.3.4-py3-none-any.whl

# Alternatively, build from the source distribution
python -m pip install ./dist/partition16s-0.3.4.tar.gz
```

The wheel contains the executable modules and reference tables. The checkout and source tarball also contain the example FASTA files under `tests/fixtures/`. Run the examples from the checkout or extracted source directory. To verify the distributions supplied with the checkout, run `(cd dist && sha256sum -c SHA256SUMS)`.

For a machine without network access, prepare the wheel and its runtime dependencies on a connected machine with a matching Python/platform. Copy the resulting `wheelhouse/` to the offline machine:

```bash
# Connected machine, from the checkout
python -m pip download --only-binary=:all: --dest wheelhouse ./dist/partition16s-0.3.4-py3-none-any.whl

# Offline machine, inside the target Python environment
python -m pip install --no-index --find-links wheelhouse partition16s==0.3.4
```

## Quick start

These examples use prealigned fixtures and run without SINA or a large reference database. Choose unused output names when repeating them.

```bash
partition16s --aligned -i tests/fixtures/vregion_test.silva_align.fasta -o regions.tsv
extractv4 --aligned -i tests/fixtures/vregion_boundary_test.silva_align.fasta -o v4example
head -n 3 regions.tsv
head -n 2 v4example/v4.fasta
wc -l regions.tsv v4example/v4.qc.tsv
```

The first run writes **8 data rows** (9 lines with the header). The second accounts for **11 ASVs** (12 lines in the QC table), with `no_v4=6 partial=3 spanning=2`. Its first spanning FASTA record is `>V4_full_576_682`, with 107 bp.

To change the minimum extracted length from **50 bp** to **80 bp**:

```bash
extractv4 --aligned -i tests/fixtures/vregion_boundary_test.silva_align.fasta -o v4length80 --min-length 80
```

On these fixtures the summary changes to `no_v4=6 spanning=2 too_short=3`. The QC table still contains all 11 ASVs.

## Raw FASTA and SINA

1. **Install SINA** if `sina --version` is unavailable. The following Linux/WSL example uses a separate Conda environment for SINA 1.7.2. In a fresh shell, activate that environment first, then activate the project venv so the two Python commands and SINA are all on `PATH`. [SINA installation guide](https://sina.readthedocs.io/en/stable/install.html) · [Bioconda package](https://bioconda.github.io/recipes/sina/README.html)

   ```bash
   conda create -n sina172 --override-channels -c conda-forge -c bioconda sina=1.7.2
   conda activate sina172
   source .venv/bin/activate
   command -v sina
   sina --version
   extractv4 --version
   ```

2. **Prepare the reference.** Obtain `SILVA_138.2_SSURef_NR99_03_07_24_opt.arb.gz` and its matching `.md5` from the SILVA 138.2 archive. From the download directory, compare the calculated digest with the publisher's digest, then decompress the verified file. Pass the decompressed `.arb` to `-r`. If a matching SINA `.sidx` is available, keep it alongside the ARB with the same filename stem. The Python tools record its checksum when it exists. The indexed reference and SINA are external to the Python package. [SILVA release 138.2 ARB files and checksums](https://www.arb-silva.de/archive/release_138.2/ARB_files)

   ```bash
   md5sum SILVA_138.2_SSURef_NR99_03_07_24_opt.arb.gz
   cat SILVA_138.2_SSURef_NR99_03_07_24_opt.arb.gz.md5
   gzip -dk SILVA_138.2_SSURef_NR99_03_07_24_opt.arb.gz
   ```

3. **Run the desired command.** Set `silva_db` to the actual path and supply your ASV FASTA. The following examples assume the ARB and `asvs.fasta.gz` are in the working directory.

   ```bash
   silva_db=SILVA_138.2_SSURef_NR99_03_07_24_opt.arb
   partition16s -i asvs.fasta.gz -r "$silva_db" -o regions.raw.tsv.gz -t 8
   extractv4 -i asvs.fasta.gz -r "$silva_db" -o v4raw -t 8 --min-length 50
   ```

Each raw command starts its own SINA process with orientation search (`--turn all`) and streams aligned records into the analysis. To run **both analyses from a single alignment**, supply the same saved, unfiltered 50,000-column FASTA to both using `--aligned`. Python processes the alignment one record at a time. `-t` controls SINA threads. V4 slicing itself is single-threaded.

## Input format

| Property | Raw FASTA with `-r` | Prealigned FASTA with `--aligned` |
| --- | --- | --- |
| Sequence | Ungapped DNA/RNA, at most 50,000 symbols per record | Exactly 50,000 columns per record in the original SILVA 138.2 opt coordinate system |
| Gap characters | Gaps cause a validation error | `-`, `.` and `~` |
| Reference files at runtime | External ARB and SINA | Bundled coordinate tables |
| stdin | Supply a file path | `-i -` accepts plain FASTA from stdin |

Use UTF-8 FASTA. A `.gz` suffix selects gzip. Each record starts with `>` followed by a nonempty ID. Sequence lines may wrap. Accepted bases are `ACGTURYSWKMBDHVN` in either case. An empty sequence, whitespace inside a sequence line, an invalid symbol or FASTQ input causes an error. This short example illustrates the **raw** file format:

```text
>ASV001 sample description
ACGTACGT
GCTAACGT
>ASV002
ACGTNRYT
```

The first whitespace-delimited header token identifies the ASV (`ASV001` above). **`extractv4` requires unique IDs** for joining QC and FASTA outputs. **`partition16s` accepts duplicate IDs** and emits one row per aligned record. Prealigned input follows file order. For raw data, SINA determines the alignment stream order. Use IDs when joining outputs to an abundance table.

Verify the source and orientation of a prealigned file. Removing all-gap columns, masking or realigning to another reference can change the coordinates even if the file has the expected width. The fixed map links 1,541 J01859.1 positions to SILVA columns. All reported *E. coli* coordinates and both ends of every core are **1-based and inclusive**. [Coordinate map](partition16s/resources/J01859.1.ecoli_silva_coord.tsv) · [V1–V9 core boundaries](partition16s/resources/vregions.ecoli.tsv)

## Command options

Use flags for scripts. The installed names `partition16s`, `partition16s.py` and `python -m partition16s` run the region caller. `extractv4`, its alias `extract-v4`, and `python -m partition16s.extract_v4` run the extractor.

| Flag | Applies to | Meaning and default |
| --- | --- | --- |
| `-i`, `--input` | Both | Required FASTA file, or `-` for prealigned stdin |
| `-o`, `--output` | Both | Required. Caller accepts a TSV path or `-` for stdout. Extractor requires a new directory path. |
| `-r`, `--silva-db` | Both | Decompressed SILVA ARB, required for raw input. Choose either `-r` or `--aligned`. |
| `--aligned` | Both | Input is already aligned. Bypasses SINA. |
| `--sina` | Both | SINA executable name or path for raw input. Default `sina` on `PATH`. |
| `-t`, `--threads` | Both | Positive integer for raw SINA alignment. Default for caller is the smaller of 16 and available CPUs. Extractor defaults to 1. |
| `--coverage-mode` | Caller | `envelope` (default) or `observed`, defined below |
| `--min-region-coverage` | Caller | Fraction in `(0, 1]`, default 0.50. Applies to each region label. |
| `--log` | Caller | Append-only log. Default `<output>.log`, or `partition16s.log` when writing TSV to stdout. |
| `--resume` | Caller | Reuse a fully verified previous output. Requires file input and file output. |
| `--force` | Caller | Replace an existing file after successfully completing the new result. |
| `--min-length BP` | Extractor | Positive integer, default 50. Applies to both output FASTA files after gap removal. A fragment exactly at the cutoff passes. |
| `-h`, `--help`, `--version` | Both | Show CLI help or installed version |
| `--help_input`, `--help_default`, `--reference-info` | Caller | Show detailed input rules, parameter defaults or JSON with the reference name, dimensions and checksums |

The extractor also accepts `extractv4 raw INPUT ARB OUTDIR [THREADS]` and `extractv4 aligned INPUT OUTDIR`. Both accept `--min-length BP`. Use a fresh directory for each extraction.

## Region assignment output

For each V1–V9 core, the denominator is its reference length. Default `envelope` coverage counts the intersection of the core with the first-to-last mapped interval, including internal gaps. `observed` counts occupied homologous reference sites within the core. A region passes when the unrounded fraction reaches the selected threshold. Consecutive passing cores are reported as `V3-V4`, separated cores as `V3+V5`, and no passing core as `NA`.

```bash
partition16s --aligned -i tests/fixtures/vregion_test.silva_align.fasta -o observed.tsv.gz --coverage-mode observed --min-region-coverage 0.75
partition16s --aligned -i tests/fixtures/vregion_test.silva_align.fasta -o regions.tsv --resume
cat tests/fixtures/ecoli_341_806.silva_align.fasta | partition16s --aligned -i - -o - --log stream.log
```

Output is tab-separated text with a header and **11 columns** in the following order. Example from the last command:

```text
asv_id	aligned_bases	ecoli_start	ecoli_end	ecoli_span	mapped_bases	mapped_fraction	insertions	deletions	v_region	region_coverage
J01859.1	466	341	806	466	466	1.000000	0	0	V3-V4	V3:1.000,V4:1.000
```

| Field | Meaning |
| --- | --- |
| `asv_id` | First FASTA header token |
| `aligned_bases` | Non-gap query bases across the alignment |
| `ecoli_start`, `ecoli_end` | First and last occupied J01859.1 positions, or `NA` when unmapped |
| `ecoli_span` | Inclusive distance (`end - start + 1`), or `NA` when unmapped |
| `mapped_bases` | Query bases occupying J01859.1 columns |
| `mapped_fraction` | Mapped bases divided by aligned bases (six decimals). An all-gap record yields zero. |
| `insertions` | Aligned bases minus mapped bases |
| `deletions` | Reference span minus mapped bases, or `NA` when unmapped |
| `v_region` | Core regions passing the threshold |
| `region_coverage` | Comma-separated `region:fraction` values for all cores with positive coverage, including those below the threshold. Rounded to three decimals after thresholding. `NA` for no overlap. |

A `.gz` output suffix selects gzip compression. File output is published after successful validation. `--resume` checks input, reference and parameter identity, output SHA256, header and row count against the completion log. Keep that log with the TSV. Streaming to stdout can leave partial output if a run fails. Diagnostics go to stderr and the log. In raw mode, a mismatch between input and aligned record counts fails the run.

## V4 extraction output

The target is the **V4 core**, J01859.1 positions **576–682** (107 reference sites) within the wider 515F/806R amplicon. These positions map to SILVA alignment columns **15,646–21,776**, inclusive. The extractor takes `aligned_seq[15645:21776]`, removes gaps and converts U to T. Query insertions between the boundary columns are retained. Missing bases are never filled. The observed fraction uses 107 as its denominator, while the length filter counts all extracted bases, including insertions and IUPAC ambiguity symbols.

| File in the output directory | Contents |
| --- | --- |
| `v4.fasta` | Length-passing fragments classified as `spanning`. Each record contains `>asv_id` and one line of ungapped, reference-oriented DNA. |
| `v4.partial.fasta` | Length-passing `partial` fragments in the same format. Either FASTA can be empty. |
| `v4.qc.tsv` | One row per input ASV, including sequences excluded from FASTA. Tab-separated with the ten columns below. |
| `run.log` | Input path, coordinate-map checksum, reference name, boundaries, length cutoff and outcome counts. Raw mode also records SINA version, threads, database checksum, available index checksum and SINA diagnostics. |

| QC field, in file order | Meaning |
| --- | --- |
| `asv_id` | Original unique ID, also used as the FASTA header |
| `status` | Mapping classification, independent of the FASTA length filter |
| `asv_ecoli_start`, `asv_ecoli_end` | First and last occupied J01859.1 positions across the **whole ASV**, or `NA` when unmapped |
| `occupied_v4_sites` | Count of non-gap query bases at the 107 homologous V4 sites |
| `observed_fraction` | `occupied_v4_sites / 107`, reported to six decimals |
| `fragment_bp` | Length of the extracted sequence after gap removal |
| `internal_inserted_bp` | `fragment_bp - occupied_v4_sites` |
| `ambiguous_bp` | Extracted symbols outside A/C/G/T after U-to-T conversion. An ambiguity at a homologous site still counts as occupied. |
| `fasta_action` | `written` for a FASTA record, `too_short` for a spanning or partial fragment below the cutoff, `not_written` for other statuses |

| `status` | Interpretation |
| --- | --- |
| `spanning` | Whole-ASV mapped endpoints reach or flank both V4 boundaries and at least one V4 site is occupied. Internal deletions can lower observed coverage. |
| `partial` | At least one V4 site is occupied and the mapped interval falls short of one or both boundaries. |
| `no_v4` | The ASV maps to the reference, with no query bases in the V4 slice. |
| `no_v4_anchor` | The ASV maps elsewhere on the reference and has only inserted bases within the V4 slice. |
| `unmapped` | No query base occupies any J01859.1 reference site. |
| `not_returned` | SINA exited successfully but omitted this input ID. Its numeric measurements are `NA`. |

For example, raising the cutoff to 80 bp in the quick start leaves the following 54 bp fragment in QC. Its alignment classification remains `partial`, and the terminal summary counts it under `too_short`.

```text
asv_id	status	asv_ecoli_start	asv_ecoli_end	occupied_v4_sites	observed_fraction	fragment_bp	internal_inserted_bp	ambiguous_bp	fasta_action
V4_half_576_629	partial	576	629	54	0.504673	54	0	0	too_short
```

Identical V4 fragments from different ASVs retain their individual IDs. For abundance analysis, join on those IDs before aggregating identical V4 sequences. The caller’s 50% region threshold and the extractor’s 50 bp minimum are independent.

## Troubleshooting

| Symptom | Check or action |
| --- | --- |
| Command missing or `--min-length` unrecognized | Activate the installation environment. Run `command -v extractv4`, `python -m pip show partition16s` and `extractv4 --version`. |
| Help has no colour | Run `extractv4 --help` in a terminal. On Linux/WSL, `env -u NO_COLOR extractv4 --help` temporarily removes the colour opt-out. Redirected output uses plain text by default. |
| SINA executable or database missing | Check `sina --version`, the path supplied to `-r` and read access to the decompressed ARB. Use `--sina /path/to/sina` for a non-default executable. |
| Unexpected alignment length | Check that each record retains all 50,000 original columns, including terminal gaps. Raw ASVs should use `-r`. |
| Duplicate ASV ID | Check the first header token. Keep unique IDs consistent between the FASTA and abundance table. |
| Existing output | For `extractv4`, supply a new directory. For `partition16s`, use `--resume` to verify an existing file or `--force` to replace it after success. |
| Few V4 records | Inspect `status`, `fragment_bp`, `fasta_action`, `observed_fraction` and `ambiguous_bp`. The summary counts sub-threshold fragments under `too_short`. |

## Development and validation

From the source checkout, install the optional development dependencies and run the checks:

```bash
python -m pip install -e '.[dev]'
python -m pytest -q
python -m ruff check partition16s tests
python -m build
```

The `dev` extra includes pytest ≥8, build ≥1, twine ≥5 and Ruff ≥0.6. Tests cover 35 historical result rows, coordinate projection, V4 selection, length-filter boundaries and mock SINA process handling. Prealigned fixture results above were checked with the installed 0.3.4 wheel. End-to-end raw alignment with a real SINA installation and external ARB remains unverified in this environment.
