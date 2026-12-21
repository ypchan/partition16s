# partition16s

Assign 16S rRNA fragments to V1–V9 cores using *E. coli* J01859.1 coordinates, or extract the V4 core or primer-defined inserts from each ASV (amplicon sequence variant). Version **0.4.1** supports multiple targets per pass.

| Command | Purpose | What `-o` names |
| --- | --- | --- |
| `partition16s` | Determine which cores each sequence covers | A TSV file, optionally gzip-compressed |
| `extract16s` | Extract one or more primer-free inserts | A **new directory** containing two FASTAs and a QC table per target plus one log |
| `extractv4` | Same extractor with the V4 core as default | A **new directory** containing two FASTA files, a QC table and a log |

All three commands accept raw FASTA with `-r` or an existing SILVA alignment with `--aligned`. Both extractors run independently of the region caller.

[Installation](#installation) · [Quick start](#quick-start) · [Raw FASTA and SINA](#raw-fasta-and-sina) · [Input format](#input-format) · [Command options](#command-options) · [Region TSV](#region-assignment-output) · [V4 outputs](#v4-extraction-output) · [Troubleshooting](#troubleshooting)

## Installation

Multi-target extraction requires 0.4.1 or later.

To install or upgrade directly from GitHub, activate your Python 3.10+ environment and run the following commands. This method requires Git and network access.

```bash
python -m pip install --upgrade "git+https://github.com/ypchan/partition16s.git@main"
partition16s.py --version
extract16s --version
extract16s --list-targets
```

For a reproducible installation, replace `main` with the full Git commit SHA. If the cluster cannot complete a Git clone, pip also accepts the source archive at `https://codeload.github.com/ypchan/partition16s/zip/<commit-sha>`.

| Dependency | Version or source | Used for |
| --- | --- | --- |
| Python | 3.10 or later | Both commands |
| NumPy | ≥1.24 | Vectorized reference-column selection and gap counts for both commands. Installed by pip. |
| `rich`, `rich-argparse` | ≥13 and ≥1.4 respectively | Terminal output and formatted help. pip installs these with the package. |
| `setuptools`, `wheel` | setuptools ≥65.6.3, wheel | Source builds. pip normally provisions the build environment. |
| SINA | Historical reference runs used 1.7.2 | Aligning raw FASTA only |
| SILVA SSURef NR99 **138.2 opt** | Exact ARB filename below | Raw alignment. The small coordinate and core-definition tables for prealigned input ship in the Python package. |

### Install from the project root

From the directory containing `pyproject.toml`, create a virtual environment and install the checkout.

```bash
python3 --version
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
partition16s --version
extractv4 --version
extract16s --version
python -m pip check
```

All version commands for this checkout should report `0.4.1`. If you already use a Python ≥3.10 Conda environment, run the pip installation inside that environment.

### Install a distribution or work offline

If you have a local wheel or source distribution, install it in the active environment. To produce these files from a checkout with the development dependencies installed, run `python -m build`.

```bash
# Prebuilt wheel
python -m pip install ./dist/partition16s-0.4.1-py3-none-any.whl

# Alternatively, build from the source distribution
python -m pip install ./dist/partition16s-0.4.1.tar.gz
```

The wheel contains the executable modules and reference tables. The checkout and source tarball also contain the example FASTA files under `tests/fixtures/`. Run the examples from the checkout or extracted source directory. If your distribution files include a checksum manifest, verify them with `(cd dist && sha256sum -c SHA256SUMS)`.

For a machine without network access, prepare the wheel and its runtime dependencies on a connected machine with a matching Python/platform. Copy the resulting `wheelhouse/` to the offline machine:

```bash
# Connected machine, from the checkout
python -m pip download --only-binary=:all: --dest wheelhouse ./dist/partition16s-0.4.1-py3-none-any.whl

# Offline machine, inside the target Python environment
python -m pip install --no-index --find-links wheelhouse partition16s==0.4.1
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

Each raw command starts its own SINA process with orientation search (`--turn all`) and passes `-t` to SINA. To run **both analyses from a single alignment**, supply the same saved, unfiltered 50,000-column FASTA to both using `--aligned`. In this mode, `-t` sets the maximum number of concurrent region assignment or V4 extraction workers.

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
| `-t`, `--threads` | Both | With `--aligned`, maximum number of assignment or extraction workers (default 1). For raw input, SINA threads (caller default is the smaller of 16 and available CPUs, extractor default 1) with one downstream worker. |
| `--coverage-mode` | Caller | `envelope` (default) or `observed`, defined below |
| `--min-region-coverage` | Caller | Fraction in `(0, 1]`, default 0.50. Applies to each region label. |
| `--log` | Both | Append live progress to this file. Default `<output>.log`, or `partition16s.log` when writing the region TSV to stdout. |
| `--log-format {text,json}` | Caller | Default `text` writes readable progress. Choose `json` for the prefixed structured events used in 0.3.6. Both support verified resume. |
| `--format-log` | Caller | Render a log from stdin to stdout. Accepts 0.3.6 structured logs and current text or structured logs. |
| `--progress-seconds N` | Both | Positive integer in seconds (default 30). Stage changes appear immediately. Timed updates go to both stderr and the log, including while waiting for input. |
| `--total-records N` | Both | Supply a known ASV count for percentages and ETA on prealigned input. The caller also accepts this display hint when viewing structured logs. |
| `--resume` | Caller | Reuse a fully verified previous output. Requires file input and file output. |
| `--force` | Caller | Replace an existing file after successfully completing the new result. |
| `--list-targets` | Extractor | Print TSV with preset names, coordinates, lengths and primer sequences. Use alone. |
| `--target PAIR` | Extractor | Preset alias or primer pair, case-insensitive. Repeat for multiple targets. Only `extractv4` and its aliases default to `core`. |
| `--primers FWD REV` | Extractor | Repeatable custom pair. Supply both gene-specific sequences in 5′ to 3′ orientation. |
| `--min-length BP` | Extractor | Positive integer, default 50. Applies to both output FASTA files after gap removal. A fragment exactly at the cutoff passes. |
| `-h`, `--help`, `--version` | Both | Show CLI help or installed version |
| `--help_input`, `--help_default`, `--reference-info` | Caller | Show detailed input rules, parameter defaults or JSON with the reference name, dimensions and checksums |

The extractor also accepts `extractv4 raw INPUT ARB OUTDIR [THREADS]` and `extractv4 aligned INPUT OUTDIR [-t N]`. Both accept `--target`, `--min-length BP` and the logging options. Use a fresh directory for each extraction.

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

For a large prealigned run in an allocation with 30 CPUs:

```bash
partition16s.py --aligned --threads 30 -i community.aligned.fasta.gz \
    -o community.regions.tsv

# From another terminal in the same working directory
tail -F community.regions.tsv.log
```

The startup header shows the local date and time zone, input, output and active workers. Hashing reports the on-disk size and read speed. During projection the counter tracks ASVs written and the mean rate since the stage began. An intermediate update shows a percentage and ETA when the total is known. Prealigned FASTA uses an open-ended count by default. If you already know the ASV count, pass `--total-records N` to the caller or to the structured-log viewer. Terminal progress updates in place. Redirected stderr and the log use separate plain-text lines. A waiting stream continues to report elapsed time.

For example, the first three progress lines for a 19.80 GiB gzip file might read

```text
10:55:41  Hash input        community.aligned.fasta.gz (19.80 GiB)
10:56:05  Hash input        19.80 GiB in 23.8s  |  852.8 MiB/s
10:56:05  Assign regions    Reading aligned FASTA
```

To read a **0.3.6 run that is already in progress**, use the 0.3.7 viewer in a second terminal. It only reads the log. Ctrl-C stops the viewer.

```bash
tail -n 12 -F community.regions.tsv.log | partition16s.py --format-log
```

The text log keeps one structured completion record for `--resume` alongside the final readable summary. The viewer omits that duplicate. For automated consumers, `--log-format json` writes the `PARTITION16S ` prefix and a JSON event on each caller log line. A different worker count, reporting interval or log format can reuse a verified prealigned output from the same software version.

## V4 extraction output

For a prealigned extraction with 12 workers, use a new output directory. A name ending in `.fasta` is also treated as a directory.

```bash
extractv4 --aligned -i community.aligned.fasta.gz -o community.v4 --threads 12

# From another terminal in the same working directory
tail -F community.v4.log
```

The live log appears beside the requested directory as soon as extraction starts. It reports the number of ASVs processed into QC, the rate and elapsed time every 30 seconds. If the aligned ASV count is known, `--total-records N` adds a percentage and ETA without a counting pass. The complete directory appears after success, with spanning fragments in `community.v4/v4.fasta`. A failed run leaves its diagnostic in the live log.

### Extract one or more primer-defined inserts

```bash
extract16s --list-targets
extract16s --aligned -i community.aligned.fasta.gz -o inserts -t 12 \
  --target v34 --target v4 --target v6

# Custom oligos, without adapters or barcodes
extract16s --aligned -i community.aligned.fasta.gz -o custom-insert \
  --primers GTGYCAGCMGCCGCGGTAA GGACTACNVGGGTWTCTAAT
```

`extract16s` requires at least one target or custom pair. `extractv4` accepts the same settings and keeps the original 107 bp core when no target is supplied. `--target v4` explicitly selects 515F/806R. The command reads the alignment once and projects each batch once. Progress counts input ASVs. Each requested target has its own outputs and contributes one QC row per ASV. Disk requirements increase with each target.

Use `--list-targets` to check oligos, since a region name can refer to several protocols. Aliases are software presets. The exact 5′ to 3′ sequences define the boundaries. `341F/785R` and `967F/1064R` select the same reference intervals as the listed 341F/805R and 967F/1046R variants, respectively. Custom forward and reverse oligos must each match J01859.1 exactly once using IUPAC ambiguity codes, on the forward and reverse-complement strands respectively. Zero hits, ambiguous placement, reversed order or overlapping primers stop extraction before reading input. Each ASV is sliced at the resulting alignment columns regardless of whether its own primers are present. This is coordinate extraction and does not predict PCR success.

Primer sources include the [EMP protocols](https://earthmicrobiome.org/protocols-and-standards/16s/), [V3–V4 and V1–V3 sequences](https://methods-in-microbiomics.readthedocs.io/en/latest/taxonomic_profiling/16S.html), [short V6 pair](https://pmc.ncbi.nlm.nih.gov/articles/PMC3246231/), [V1–V2 and V5–V7 examples](https://www.starseq.com/life-science/next-generation-sequencing/microbiome-analysis/) and [1492R variant](https://journals.asm.org/doi/reader/tables/10.1128/spectrum.01673-25). The program calculates all coordinates from the bundled reference.

### Check the input and extract the 515F/806R insert

Use the original 50,000-column SINA output. Check the first record of each candidate, including wrapped FASTA lines. A width of 50,000 is necessary. Confirm SILVA 138.2 opt provenance separately.

```bash
python - <<'PY'
from pathlib import Path
from partition16s.fasta import iter_fasta, open_text
for file in ("community.fasta.gz", "community.aligned.fasta.gz"):
    if Path(file).is_file():
        with open_text(file) as handle:
            name, seq = next(iter_fasta(handle))
            print(file, name, len(seq))
PY

extractv4 --aligned --target 515f-806r -i community.aligned.fasta.gz -o community.v4.515f-806r -t 12
```

| Alias | Target | J01859.1 positions | SILVA columns (inclusive) | Reference bp |
| --- | --- | --- | --- | ---: |
| `core` | `core` | 576–682 | 15646–21776 | 107 |
| `v12` | `27f-338r` | 28–336 | 1043–6333 | 309 |
| `v13` | `27f-534r` | 28–516 | 1043–13126 | 489 |
| `v19` | `27f-1492r` | 28–1490 | 1043–43159 | 1463 |
| `v3` | `341f-534r` | 357–516 | 6427–13126 | 160 |
| `v34` | `341f-805r` | 357–783 | 6427–23442 | 427 |
| `v34-806r` | `341f-806r` | 357–785 | 6427–23445 | 429 |
| `v4` | `515f-806r` | 533–785 | 13862–23445 | 253 |
| `v45` | `515f-926r` | 533–905 | 13862–27655 | 373 |
| `v57` | `799f-1193r` | 799–1175 | 25291–37694 | 377 |
| `v6` | `967f-1046r` | 985–1044 | 31188–33284 | 60 |

On the packaged J01859.1 sequence, 515F binds at 514–532 and 806R at 786–805. The insert is the open interval between SILVA columns 13,861 and 23,446, using `aligned_seq[13861:23445]`. Site 785 maps to column 23,444. Column 23,445 can contain a query insertion immediately before the reverse primer. The extractor projects reference boundaries without requiring primer matches on each ASV, so primer-trimmed inputs are supported. Region calling still uses the original V1–V9 cores.

Both modes remove gaps, convert U to T and retain insertions within the selected slice. Missing bases are never filled. The default minimum length is 50 bp. Spanning reads can vary in length. Inspect their length distribution before choosing any tighter filter.

```bash
awk -F '\t' '$2=="spanning" && $10=="written" {n[$7]++} END {for (bp in n) print bp, n[bp]}' community.v4.515f-806r/515f-806r.qc.tsv | sort -n
```

The following file and QC names describe the default V4 core. For a primer pair replace the `v4` filename prefix with the lowercase pair name, e.g. `341f-805r.fasta`, `341f-805r.partial.fasta` and `341f-805r.qc.tsv`. A single custom pair uses `custom`, multiple custom pairs use `custom1`, `custom2`, etc. Primer targets use `occupied_target_sites`, `no_target` and `no_target_anchor` in place of `occupied_v4_sites`, `no_v4` and `no_v4_anchor`. Each fraction uses the corresponding reference length. The shared minimum length applies to all targets. Consider `--min-length 1` for very short inserts or to retain all anchored fragments for later QC.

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
| `occupied_v4_sites` | Count of non-gap query bases at the selected homologous V4 sites |
| `observed_fraction` | `occupied_v4_sites / reference_sites` (107 for the core), reported to six decimals |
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
| An existing 0.3.5 run shows `Threads 1` and a quiet log | In that version prealigned projection is serial and the log has no periodic updates. In the output directory, check whether the size of `.<output-name>.*.tmp` grows. An upgraded caller takes effect on the next invocation. |
| An existing `extractv4` run from 0.3.7 or earlier is silent | Those versions extract serially from aligned input and print counts at completion. In the output parent directory, run `ls -l -- .<output-name>.*/v4.qc.tsv` with the actual directory name. Size and modification time track staged QC output. On success the file moves to `<output-name>/v4.qc.tsv`. |

## Performance on prealigned FASTA

Both commands stream records and use NumPy to select 1,541 homologous reference columns from each 50,000-column alignment. A single reader handles FASTA and gzip decompression. Concurrent workers process bounded batches, and one writer emits results in input order. Throughput also depends on reading, decompressing and writing. The region caller accepts duplicate IDs and counts all non-gap symbols, including insertions. The V4 extractor keeps the IDs in memory for uniqueness checks, computes endpoints and occupied target sites from reference columns, then slices the original alignment to preserve internal insertions. Neither command requires pandas.

For the 0.3.6 check, 21 bundled aligned fixture sequences were cycled into a gzip level 1 file with 16,384 distinct record IDs and 50,000 columns per record. On a local machine with 16 available logical CPUs, Python 3.10.13 and NumPy 1.24.3, the median wall times for the installed `partition16s.py --aligned` command in envelope mode were:

| Installed caller | Requested `--threads` | Median wall time |
| --- | ---: | ---: |
| 0.3.5 | 30 (one effective worker) | 2.54 s |
| 0.3.6 | 1 | 1.97 s |
| 0.3.6 | 30 (worker limit) | 2.10 s |

Each case had one warm-up and three timed CLI processes in rotating order. Timings include startup, gzip input, checksums and writing an uncompressed TSV. All outputs matched byte for byte. A single worker was fastest on this input. These timings cover local fixtures only.

Historical single-worker elapsed times in seconds, including interpreter startup, input validation, file I/O and output writing:

| Command and input | 0.3.4 | 0.3.5 | Speedup |
| --- | ---: | ---: | ---: |
| Caller, envelope, FASTA | 1.157 | 0.903 | 1.28× |
| Caller, observed, FASTA | 1.131 | 0.895 | 1.26× |
| Extractor, FASTA | 0.843 | 0.520 | 1.62× |
| Caller, envelope, FASTA.gz | 1.125 | 0.872 | 1.29× |
| Caller, observed, FASTA.gz | 1.137 | 0.897 | 1.27× |
| Extractor, FASTA.gz | 1.006 | 0.730 | 1.38× |

The benchmark cycled through the 28 aligned records in the bundled FASTA fixtures to make 4,096 unique IDs, each with 50,000 columns. Both versions read the same plain FASTA or gzip level 1 copy and wrote uncompressed results on a local temporary filesystem. Values are medians of three new CLI processes per case after one warm-up, with version order alternated. Python 3.10.13 and NumPy 1.24.3 were used. Region TSVs, both V4 FASTAs and V4 QC TSVs matched byte for byte. With only eight records, NumPy startup increased median wall time from 0.132 to 0.194 s for the caller and from 0.069 to 0.181 s for the extractor. These measurements cover prealigned inputs only.

## Development and validation

From the source checkout, install the optional development dependencies and run the checks:

```bash
python -m pip install -e '.[dev]'
python -m pytest -q
python -m ruff check partition16s tests
python -m build
```

The `dev` extra includes pytest ≥8, build ≥1, twine ≥5 and Ruff ≥0.6. Tests cover historical result rows, coordinate projection, V4 selection, length-filter boundaries and mock SINA process handling. The 0.3.6 regressions exercise overlapping projection workers, both coverage modes against the single-record implementation, ordered output on gzip input, invalid symbols, verified resume and live log updates while stdin remains open. End-to-end raw alignment with a real SINA installation and external ARB remains unverified in this environment.

The 0.3.7 checks cover local timestamps and readable units in a 0.3.6 log, terminal updates, plain text in pipes, and verified resume with both log formats. They also check the display with an unknown, correct, or underestimated ASV total. A 12-worker run on the 16,384-record gzip fixture produced a region TSV byte-for-byte identical to the 0.3.6 result.

For 0.3.8, the 12-worker V4 extractor produced both FASTA files and the full QC table byte-for-byte identically to 0.3.7 on the same 16,384-record gzip fixture. Regression checks exercise V4 progress on an open input pipe, ordered output when workers finish out of order, and the persistent failure log.

For 0.4.1, regression tests compare all ten presets and a custom pair to independent J01859.1 slices in one batch projection. They also compare the primer-free fragment to J01859.1 positions 533–785, check a core-only fragment as partial, exclude both primer edges, and preserve a terminal insertion (254 bp) and a single-site deletion (252 bp). These are fixture checks. The full community alignment has not been tested here.
