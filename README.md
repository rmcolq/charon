# Charon
_Clean Host Associated Reads Out Nanopore_

<img src="./docs/charon_logo.svg" width="400">

Probabilistically identify the host and microbial reads in a metagenomic dataset.

[TOC]: #

# Table of Contents
- [Introduction](#introduction)
- [Quick Start](#quick-start)
- [Installation](#installation)
- [Usage](#usage)


## Introduction

Charon allows indexing and classification of long reads into a small number of categories (<256 categories with 
references provided by <256 files) with the additional option of extracting one of these categories.

It was developed to classify metagenomic reads as either microbial or host. Unlike other de-hosting methods, it 
calculates a probability score of a read _belonging to a given category and not the other categories._
Other metagenomic de-hosting methods piggy-back off taxnomic classification methods (which give too specific taxonomic 
information) or mapping methods (which give too specific alignment information), neither of which provided probability
scores which could be used to set an acceptable threshold for e.g. releasing metagenomic data into the public domain.

## Quick Start

### Download an Index

Pre-built indexes are published on Zenodo: one record for
[nanopore reads](https://doi.org/10.5281/zenodo.24559698) and one for
[Illumina reads](https://doi.org/10.5281/zenodo.24531993). `charon fetch` downloads one, checks its md5 against
Zenodo, and decompresses it:

```
charon fetch --list                        # what is available, with download sizes
charon fetch                               # charon_big.nanopore.idx
charon fetch --host-only                   # charon_big_host_only.nanopore.idx, for dehost
charon fetch --tech illumina --size small -o db/
```

- `--tech` is `nanopore` (the default) or `illumina`. `--size big` (the default) has 200 human assemblies,
  `--size small` has 4. Each has human and microbial categories. `--host-only` gives the big index with just the human category; there is no small host-only index.
- The download size is printed before it starts. Big nanopore is about 6.3 GB to download (7.3 GB on disk); big
  Illumina is 28.7 GB on disk. While decompressing, both the `.gz` and the index are on disk.
- The index is written to `-o DIR`, else `$CHARON_DB` if set, else the current directory.
- An interrupted download resumes when you rerun the same command. Rerunning after it finishes does nothing unless
  Zenodo has a newer version of the index; then `--force` replaces it. Where each index came from is recorded in
  `<index>.source.tsv`.
- `--record ID` fetches a specific Zenodo version instead of the latest, and `--keep-gz` keeps the downloaded `.gz`.
- These indexes need Charon v1.1.7 or later; `charon fetch` checks the index format before downloading.
- The assembly lists, download scripts and QC checks that built these indexes are in
  [charon-index-build](https://github.com/rmcolq/charon-index-build) (v1.0.0). Each Zenodo record's README lists the
  index sizes, md5s and memory needs. The earlier long-read index built with Charon v1.0.4 is still available as
  [version 1 of the nanopore record](https://zenodo.org/records/15398095).
- `charon fetch` downloads with the `curl` program (set `CHARON_CURL` to use one that is not on the `PATH`).

### Build an Index

This takes a tab separated file as input; the first column specifies the path to a reference file, the second column specified the name of the category which they belong to.

```
$ cat example.tab
/path/to/file1.fq.gz    microbial
/path/to/file2.fq.gz    microbial
/path/to/file3.fq.gz    host
```

The index can then be built with:
```
charon index -t 8 --profile nanopore <example.tab>
```

`--profile` chooses parameters for the read technology the index will classify: `nanopore` (w 41, k 19) or
`illumina` (w 27, k 19, a smaller window so short reads get enough minimisers). Build one index per technology you
need. Unless `--prefix` is given, the index is written to `<example.tab>.w<w>k<k>.idx`, so the two profiles give
`example.tab.w41k19.idx` and `example.tab.w27k19.idx`. `-w` and `-k` can also be set directly.

### Dehost

Classify `reads.fq.gz` using the categories in the index (one of which must be "host" or "human"):

```
charon dehost -t 8 --db <example.tab.w41k19.idx> <reads.fq.gz>
```

Additionally extract the microbial fraction of the input dataset

```
charon dehost -t 8 --db <example.tab.w41k19.idx> <reads.fq.gz> --extract microbial --prefix <prefix>
```

#### Host-only index

An index with only the host category (a single `human` or `host` category in the tab file) can also be used with `dehost`.
There is no microbial category to compare against, so reads are called from the host category alone, in the same two-sided way
as with a full index:
- `human` (or `host`) when the read has enough host-unique hits (`--confidence`) and the model supports it coming from the host;
- `non_host` when the read has almost no host-unique hits (below `--host_unique_prop_lo_threshold`) and the model supports it not
  coming from the host;
- otherwise the read is left uncalled (`U`), e.g. a short read that looks like host but has too few host-unique hits to be called.

Reads filtered for length or quality have status `F`, as with a full index. This is the closest equivalent to other host depletion
tools, which also only look for the host, and is intended for evaluating how much the microbial category adds.

```
charon dehost -t 8 --db <host_only.tab.w41k19.idx> <reads.fq.gz> --extract all --prefix <prefix>
```

Reads called `non_host` are extracted as `<prefix>_non_host`. Like the uncalled reads of a full index, uncalled and filtered reads
are not extracted. Add `--keep-uncalled` to also write the uncalled reads to `<prefix>_non_host`, i.e. keep every read that passes
the filter and is not called host (the behaviour of earlier versions). `classify` still needs at least two categories.

## Installation

### Docker image
A docker image is hosted on dockerhub and can be pulled using
```
docker pull rmcolq/charon
```

### Building from source
Charon has been developed on MacOS and Unix. 
Requires a compiler for C++20, cmake > 3.9 and zlib. `charon fetch` also needs the `curl` program at run time
(installed on macOS and most Linux systems).

```
git clone https://github.com/rmcolq/charon.git
cd charon
mkdir -p build
cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
```

## Usage 

### Dehost
```
Dehost read file into host and other using index.
Usage: bin/charon dehost [OPTIONS] <fastaq>

Positionals:
  <fastaq> FILE [required]              Fasta/q file
  <fastaq> FILE                         Paired Fasta/q file

Options:
  -h,--help                             Print this help message and exit
  
  --db FILE [required]                  Prefix for the index.
  
  -e,--extract STRING                   Reads from this category in the index will be extracted to file (options host, microbial, all).
  --prefix PATH                         Prefix path for output extracted read files
  
  --chunk_size INT                      Read file is read in chunks of this size, to be processed in parallel within a chunk. [default: 100]
  --lo_hi_threshold FLOAT               Threshold used during model fitting stage to decide if read should be used to train lo or hi distribution. [default: 0.15]
  --num_reads_to_fit INT                Number of reads to use to train each distribution in the model. [default: 5000]
  -d,--dist STRING                      Probability distribution to use for modelling. [default: kde]
  
  --min_length INT                      Minimum read length to classify (per mate for paired reads, default 70 when paired). [default: 140]
  --min_quality INT                     Minimum mean read quality to classify, the phred score of the mean base error probability (over both reads for a pair). [default: 7]
  --min_compression FLOAT               Minimum read gzip compression ratio to classify, a measure of how much information is in the read (default 0 when paired). [default: 0]
  --confidence INT                      Minimum difference between the top 2 unique hit counts. [default: 7]
  --host_unique_prop_lo_threshold FLOAT Require non-host reads to have unique host proportion below this threshold for classification (default 0.05 when paired). [default: 0.04]
  --min_proportion_diff FLOAT           Minimum difference between the proportion of (non-unique) kmers found in each category (default 0.28 when paired). [default: 0.07]
  --min_probability_diff FLOAT          Minimum difference between the probability found in each category. [default: 0]
  --low_complexity_compression FLOAT    Reads with compression below this are called non-host only if at least --low_complexity_unique_prop of their k-mers are unique to the non-host category; otherwise they are left uncalled. 0 turns this off (default 0.3 when paired). [default: 0.25]
  --low_complexity_unique_prop FLOAT    Minimum proportion of k-mers unique to the non-host category for a low-complexity read to be called non-host (default 0.3 when paired). [default: 0.3]
  
  --log FILE                            File for log
  -t,--threads INT                      Maximum number of threads to use. [default: ]
  -v                                    Verbosity of logging. Repeat for increased verbosity
```

The threshold defaults depend on the input. A single read file (nanopore) uses the `[default: …]` values. Paired read
files (Illumina) use the "when paired" values for `--min_length`, `--min_compression`, `--host_unique_prop_lo_threshold`,
`--min_proportion_diff`, `--low_complexity_compression` and `--low_complexity_unique_prop`, unless the option is given. The paired defaults
were chosen, together with a paired `--min_compression` of 0.3, so that in a real-read Illumina mixture of human, MTB
and Zymo runs no human pair left called microbial is human by BLAST; they cost about 0.4 points of microbial pairs
there. That paired `--min_compression` filter is now off (0), replaced by the low-complexity guard at 0.3 (see below),
which still needs checking on the full Hall Illumina runs. `--min_length` applies to each mate, so it must
be below the mate length.

`--low_complexity_compression` and `--low_complexity_unique_prop` guard the non-host call against low-complexity
host reads. Long AT-rich human repeats (GC near 3%, several kb) have few human-unique k-mers, so they were called
microbial. A read with compression below 0.25 is now called non-host only if at least 30% of its k-mers are unique to
the non-host category; otherwise it is left uncalled (`U`) and not extracted. Microbial reads keep a high non-host-unique
share even when repetitive (a median of 0.64 for bacteria, against 0.12-0.17 for these human repeats). Unlike
`--min_compression`, the guard does not stop a low-complexity read being called host. With a host-only index there is
no non-host category, so the guard does not apply. Set `--low_complexity_compression 0` for the earlier behaviour.
Paired reads use 0.3 for both values. Up to this version, paired reads instead had `--min_compression 0.3`, which left
every read below 0.3 uncalled, whether host or not; give `--min_compression 0.3` for that behaviour.

`--min_quality` is compared with the read's `mean_quality` (see Outputs), the phred score of its mean base error
probability. Up to v1.1.8 this was the arithmetic mean of the phred scores, with defaults of 15 for `dehost` and 10
for `classify`. The new default of 7 filters about as many reads as the old 15 did on simulated nanopore reads, where
the old cut-off of 15 corresponded to about Q7 on the new scale.

Outputs:

1. `[U,C,F]` unclassified, classified, or filtered
2. `read_id`
3. `call` which of the index categories it has been called as, or `non_host` for a host-only index ("" if no call)
4. `length` length of read
5. `num_hashes` number of hashed kmers in the read
6. `mean_quality` mean quality of the read: the phred score of the mean base error probability, `-10 log10(mean(10^(-q/10)))` over its base qualities (over the bases of both reads for a pair), as reported by Dorado and NanoPlot. Releases up to v1.1.8 reported the arithmetic mean of the phred scores instead, which is much higher for reads with a mix of good and bad bases (half Q30 and half Q5 bases give 17.5 by the arithmetic mean but 8.0 by error probability).
7. `confidence_score` the difference between the number of hits assigned uniquely to called category vs next highest (capped at 255). 
7. `compression` the gzip compression ratio of the read, a measure of the information/complexity of the read.
8. `details` a space separated breakdown. For each category, lists `category_name:count_hits:proportion_of_hits_for_category:proportion_of_hits_unique_to_category:assigned_probability`. 

The probability score is the relative probability of seeing the number of unique hits against this category if the read is truly from the positive distribution, rather than the negative distribution.

Reads removed before classification, because they are shorter than `--min_length` (for a pair, either read) or have a mean quality below `--min_quality`, are not dropped: each has a row with status `F`, so every read of the input appears in the table. For these rows `call` is empty, `num_hashes` and `confidence_score` are 0, `compression` is `NA`, and `details` holds the reason, `filter:too_short` or `filter:low_quality`. `length` is the sum of both reads for a pair. Filtered reads are not extracted.

If `extract_file` and `--prefix` specified, will output a file with a subset of input reads belonging to the names index category. Specifying `--extract all` will generate a file for both host and microbial reads (excludes unclassified; for a host-only index the categories are `human` and `non_host`, and `--keep-uncalled` adds the unclassified reads to `non_host`).

---

## Credits

**Design & development:** [Rachel Colquhoun](https://github.com/rmcolq)

**Coding:** [Rachel Colquhoun](https://github.com/rmcolq), with collaboration from ELM Qwen-3.5 for release 1.1.0

---

## Funding

Development of Charon has been supported by:

- **Wellcome Trust** — through the [ARTIC Network](https://artic.network/), a project developing rapid genomic surveillance and outbreak response tools for viral pathogens (Discretionary Award 313694/Z/24/Z and Collaborative Award 206298/Z/17/Z).
- **Gates Foundation** — supporting open-source genomic epidemiology tools for global health.

### The ARTIC Network

The [ARTIC Network](https://artic.network/) is a collaborative project focused on real-time genomic surveillance of viral outbreaks. It develops open laboratory protocols, bioinformatics pipelines, and analysis tools — including Charon — to enable rapid phylogenetic analysis during public health emergencies. ARTIC tools have been deployed in responses to Ebola, SARS-CoV-2, and other viral outbreaks worldwide.
