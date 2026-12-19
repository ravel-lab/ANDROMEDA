![logo](./src/logo.png)

# ANDROMEDA

Command-line tools for profiling oral metagenomes against the **ANDROMEDA** oral microbiome gene catalog: map reads, compile counts, and compute taxonomic and functional profiles.

```
ANDROMEDA init             # download a database release and build the bowtie2 index (once)
ANDROMEDA map              # align one sample's reads and count reads per gene
ANDROMEDA compile          # combine all samples into one annotated .h5ad
ANDROMEDA relabd           # gene-length-corrected relative abundance of taxa or a function
ANDROMEDA function_by_taxa # which taxa contribute to each function
```

## Installation

bowtie2 (≥ 2.5) and samtools (≥ 1.13) must be on your `PATH`. The easiest route is conda:

```bash
conda env create -f environment.yml
conda activate andromeda
pip install .
ANDROMEDA --help
```

Run the tests with `pytest`.

## The database folder

All other commands take `--db DIR`, a folder holding one ANDROMEDA release:

| File | Contents |
|---|---|
| gene FASTA (`.fasta`/`.fa`/`.fna`, optionally `.gz`) | catalog sequences |
| `<PREFIX>.*.bt2` (or `.bt2l`) | bowtie2 index built from the FASTA |
| `*GENE_LENGTHS*.tsv` | gene ID, length |
| `*GENE_TAXA*.tsv` | `gene`, `taxa` |
| `*FUNCTION*.tsv` | `gene` + eggNOG-mapper columns (`COG_category`, `KEGG_ko`, `CAZy`, `PFAMs`, …) |
| `andromeda_db.json` | manifest naming the files above; written by `ANDROMEDA init` |

### Setting it up: `ANDROMEDA init`

Run this once per database release:

Current release: https://doi.org/10.6084/m9.figshare.35012502

```bash
# from a Figshare article (ID or URL); private articles need --token or $FIGSHARE_TOKEN
ANDROMEDA init -o ANDROMEDA_DB --figshare 12345678 -t 32

# from direct download links on any host
ANDROMEDA init -o ANDROMEDA_DB --url https://host/ANDROMEDA.fasta.gz https://host/01_ANDROMEDA_GENE_LENGTHS.tsv ...

# from files you already placed in the folder
ANDROMEDA init -o ANDROMEDA_DB --skip-download --db-version 08032026 -t 32
```

`init` runs these steps:

1. It downloads every file of the release and checks each against its Figshare MD5 checksum. Files already present and verified are skipped, so an interrupted download can simply be rerun.
2. It builds the bowtie2 index (`bowtie2-build --seed 999 --threads N`), unless one already exists. `--force` re-downloads and rebuilds.
3. It writes `andromeda_db.json`, including a version label (`--db-version`, or the Figshare article version by default). That label is stored in every `.h5ad` compiled from this database.

| Option | Meaning |
|---|---|
| `--fasta FILE` | which FASTA to index, if the folder has more than one |
| `--index-name PREFIX` | name of the bowtie2 index inside the folder (default: `ANDROMEDA_INDEX`) |
| `-t`, `--seed` | threads and random seed for bowtie2-build (defaults: 8, 999) |
| `--figshare-version N` | a specific version of the Figshare article (default: latest) |

Building the index for the full catalog takes a while and a lot of memory, so on a cluster run `init` as a job with plenty of threads. The bowtie2-build output goes to `bowtie2-build.log` in the folder.

A folder set up by hand also works: without a manifest, files are recognized by the names in the table above. Individual files can also be given explicitly (`-x` for `map`; `--lengths/--taxa/--functions` for `compile`).

## Workflow

### 1. `ANDROMEDA map` — one sample at a time

```bash
ANDROMEDA map -r sample1.fastq.gz --db ANDROMEDA_DB -s sample1 -o outs/ -t 8
```

Single-end reads only. Several FASTQ files after `-r` are treated as one sample.

Outputs in `outs/`:

| File | Contents |
|---|---|
| `sample1.out` | reads assigned per gene (`Gene`, `Count`) |
| `sample1.map_stats.tsv` | reads assigned, multi-mapped, tied; genes detected |
| `sample1.bowtie2.log` | bowtie2 alignment summary |

How reads are assigned:

1. bowtie2 reports up to 10 alignments per read. The defaults are `-N 0 -L 20 -D 20 -R 3 -k 10 --end-to-end`, which can be changed with `--bowtie2-opts`.
2. `samtools coverage` computes the percentage of each gene's length covered by reads.
3. Each read goes to the gene, among its hits, with the highest percent coverage. Ties go to the alphabetically first gene ID.

The SAM output is streamed: no SAM file is written, and reads are assigned one at a time rather than loaded into memory. Intermediate files go to `--tmp-dir` (default: the output folder) and are deleted afterwards unless `--keep-tmp` is given.

For clusters, see `examples/slurm_map_array.sh`. The scheduler wraps the command; the tool itself has no SLURM dependency.

### 2. `ANDROMEDA compile`

```bash
ANDROMEDA compile -i outs/ --db ANDROMEDA_DB -o counts.h5ad
```

This builds an AnnData object:

- **X**: samples × genes, raw read counts (sparse integers).
- **obs**: `total_reads`, `genes_detected` for each sample.
- **var**: `length`, `taxa`, and every column of the functional table, stored as raw strings.
- **uns['andromeda']**: package and database versions, the command used, and the fraction of genes with several values in each annotation column.

Genes without a taxonomic assignment are kept with `taxa = UNDEF_TAXA`, because they may still carry functions. Use `--drop-unannotated-taxa` to leave them out. `compile` stops with an error if any detected gene has no length in the database.

### 3. `ANDROMEDA relabd`

```bash
ANDROMEDA relabd -i counts.h5ad -f taxa    -o results/study
ANDROMEDA relabd -i counts.h5ad -f KEGG_ko -o results/study --raw-counts
```

`-f` accepts `taxa` or any annotation category column: `KEGG_ko`, `COG_category`, `EC`, `CAZy`, `PFAMs`, `KEGG_Pathway`, `KEGG_Module`, `KEGG_Reaction`, `GOs`, `BRITE`, `KEGG_TC`, `BiGG_Reaction`, `KEGG_rclass`. The aliases `KEGG`, `COG`, `PFAM`, `GO`, `pathway`, and `module` also work. Free-text columns (`Description`, `Preferred_name`) are rejected.

Relative abundance is always gene-length corrected:

```
relabd(feature) = Σ_genes in feature (reads / length)  /  Σ_all features (reads / length)
```

| Output | Contents |
|---|---|
| `<PREFIX>.<FEATURE>.relabd.tsv` | relative abundance; features × samples, columns sum to 1 |
| `<PREFIX>.<FEATURE>.counts.tsv` | with `--raw-counts`: summed reads, no length correction or normalization |
| `<PREFIX>.taxa.detected_genes.tsv` | taxa only: detected genes per species per sample |
| `<PREFIX>.taxa.relabd_unfiltered.tsv` | taxa, with `--write-unfiltered`: before redistribution |
| `<PREFIX>.taxa.redistribution_log.tsv` | taxa: what moved where, per sample and genus |

### 4. `ANDROMEDA function_by_taxa`

```bash
ANDROMEDA function_by_taxa -i counts.h5ad -f KEGG_ko -o results/study
```

This writes `<PREFIX>.<FEATURE>.by_taxa.contribution.tsv.gz`, with one row per (function, taxon) pair seen in any sample and one column per sample:

```
function  taxa                     sample1  sample2  ...
K00001    Streptococcus mitis      0.376    0.402
K00001    Veillonella parvula      0.168    0
K00001    UNDEF_TAXA               0.058    0.031
```

Each value is the taxon's gene-length-corrected share of the function in that sample. Within a sample, a function's values sum to 1 over taxa, or are all 0 if the function wasn't detected there.

With `--raw-counts`, `<PREFIX>.<FEATURE>.by_taxa.counts.tsv.gz` has the same layout with read counts instead (no length correction). Summing it over taxa reproduces `relabd --raw-counts` for the same `--multi` setting.

Reads from genes without a taxonomic assignment are reported under `UNDEF_TAXA`. pandas and R read the `.gz` files directly.

## Options shared by `relabd` and `function_by_taxa`

### Genes with several annotations (`--multi`)

Many columns list several values per gene, e.g. `ko:K00001,ko:K00002` or `GH13,CBM48`. `compile` reports how common this is for each column.

| Mode | Behaviour |
|---|---|
| `first` (default) | the gene counts only toward its first listed value |
| `split` | its reads are divided equally among its values; totals still equal mapped reads |
| `full` | every value gets all its reads; totals exceed mapped reads |

Before splitting, values are cleaned:

- The `ko:` prefix is removed from `KEGG_ko`.
- `koNNNNN` and `mapNNNNN` pathways are treated as the same pathway.
- Multi-letter COG categories (`KL`) count as separate letters.
- Duplicate values within a gene are removed.

### Unannotated genes (`--include-unannotated`)

By default, genes with no value in the chosen column are left out, so abundances are relative to annotated reads. With `--include-unannotated`, they appear as an `UNANNOTATED` row (or `UNDEF_TAXA` for taxa), and abundances are relative to all mapped reads.

### Genus-level redistribution

A species is **undersupported** in a sample when fewer than `--min-genes` (default 10) of its genes are detected there. Its abundance is passed to the well-supported species of the same genus.

| Option | `relabd -f taxa` | `function_by_taxa` |
|---|---|---|
| `--redistribute even` | split equally among well-supported relatives (**default**) | same, per feature |
| `--redistribute proportional` | in proportion to the recipients' abundance | in proportion to the recipients' length-corrected abundance of that feature |
| `--redistribute none` | off | off (**default**) |
| `--orphan keep` (default) | if no species in the genus is well supported, leave them as they are | if no well-supported relative carries the feature, the reads stay with the original species |
| `--orphan drop` | remove them and renormalize the sample | remove those reads |

In `function_by_taxa`, reads only move to relatives that also carry that feature in the sample, so no species is credited with a function it lacks. A species' support is always judged by its detected genes across all functions, as in `relabd`. `UNDEF_TAXA` never gives or receives. Redistribution can make raw read values fractional.

The genus is the first word of the taxa label (`Genus species`, `Genus_species`, `Genus_species_strain`). See `get_genus` in `src/andromeda/annotations.py`.



---
LLMs and Generative AI were used for software development. All software was reviewed and tested by authors before release. Please report issues, comments, and/or suggestions by submitting an Issue. 
