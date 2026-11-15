"""ANDROMEDA map: align single-end reads to the catalog and count reads per gene.

Pipeline
--------
1. bowtie2 aligns reads (up to -k alignments per read). Its SAM output is
   streamed once and split two ways:
     - into `samtools sort` -> coordinate-sorted BAM (for per-gene coverage);
     - into a compact read<TAB>gene file. bowtie2 writes all alignments of a
       read consecutively, so reads can later be processed one at a time.
2. `samtools coverage` gives the percentage of each gene's length covered.
3. Each read is assigned to the gene, among its hits, with the highest
   percent coverage. Ties go to the alphabetically first gene ID.
4. Assigned reads are counted per gene and written to <OUTDIR>/<SAMPLE>.out.
"""

import shlex
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from .db import resolve_index
from .utils import AndromedaError, log, require_executable, sample_name_from_fastq

DEFAULT_BOWTIE2_OPTS = "-N 0 -L 20 -D 20 -R 3 -k 10 --end-to-end"


def add_arguments(p):
    io = p.add_argument_group("input/output")
    io.add_argument("-r", "--reads", nargs="+", required=True, metavar="FASTQ",
                    help="Single-end FASTQ file(s) for ONE sample (gzip OK). Several files "
                         "are aligned together and counted as one sample.")
    io.add_argument("-x", "--index", metavar="PREFIX",
                    help="bowtie2 index prefix. Not needed if --db is given.")
    io.add_argument("--db", metavar="DIR",
                    help="ANDROMEDA database folder (the index is found inside it).")
    io.add_argument("-s", "--sample", metavar="NAME",
                    help="Sample name, used for output file names "
                         "(default: first FASTQ file name without extension).")
    io.add_argument("-o", "--outdir", required=True, metavar="DIR",
                    help="Output folder. Writes <SAMPLE>.out (gene counts), "
                         "<SAMPLE>.map_stats.tsv and <SAMPLE>.bowtie2.log.")
    io.add_argument("--tmp-dir", metavar="DIR",
                    help="Folder for intermediate files (default: the output folder). "
                         "Needs room for a sorted BAM of the sample.")
    io.add_argument("--keep-tmp", action="store_true",
                    help="Keep intermediate files (BAM, coverage, hits) instead of deleting them.")
    io.add_argument("-f", "--force", action="store_true",
                    help="Overwrite an existing <SAMPLE>.out.")

    al = p.add_argument_group("alignment")
    al.add_argument("-t", "--threads", type=int, default=8,
                    help="Threads for bowtie2 and samtools sort (default: 8).")
    al.add_argument("--seed", type=int, default=999, help="bowtie2 random seed (default: 999).")
    al.add_argument("--bowtie2-opts", default=DEFAULT_BOWTIE2_OPTS, metavar="STR",
                    help=f"bowtie2 alignment options (default: '{DEFAULT_BOWTIE2_OPTS}'). "
                         "--seed, --threads, --no-unal and --sam-no-qname-trunc are always added.")
    al.add_argument("--sort-mem", default="1G", metavar="MEM",
                    help="Memory per thread for samtools sort (default: 1G).")
    al.add_argument("--bowtie2", metavar="PATH", help="bowtie2 executable (default: from PATH).")
    al.add_argument("--samtools", metavar="PATH", help="samtools executable (default: from PATH).")


def run(args):
    reads = [Path(r) for r in args.reads]
    missing = [str(r) for r in reads if not r.exists()]
    if missing:
        raise AndromedaError(f"Read file(s) not found: {', '.join(missing)}")
    if any("," in str(r) for r in reads):
        raise AndromedaError("Read file paths cannot contain commas (bowtie2 uses commas as separators).")

    index = resolve_index(args.index, args.db)
    bowtie2 = require_executable("bowtie2", args.bowtie2)
    samtools = require_executable("samtools", args.samtools)

    sample = args.sample or sample_name_from_fastq(reads[0])
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / f"{sample}.out"
    if out_path.exists() and not args.force:
        raise AndromedaError(f"{out_path} already exists. Use --force to overwrite.")

    tmp_root = Path(args.tmp_dir) if args.tmp_dir else outdir
    tmp_root.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f".andromeda_{sample}_", dir=tmp_root))
    log.info("Sample %s: %d read file(s), index %s", sample, len(reads), index)
    log.debug("Working folder: %s", work)

    try:
        hits = work / "hits.tsv"
        bam = work / "sorted.bam"
        align(bowtie2, samtools, index, reads, hits, bam, work,
              threads=args.threads, seed=args.seed, opts=args.bowtie2_opts,
              sort_mem=args.sort_mem, bowtie2_log=outdir / f"{sample}.bowtie2.log")

        cov_path = work / "coverage.tsv"
        log.info("Computing gene coverage")
        _run([samtools, "coverage", str(bam), "-o", str(cov_path)], "samtools coverage")
        coverage = read_coverage(cov_path)

        log.info("Assigning reads to genes")
        counts, stats = assign_reads(hits, coverage)
        write_counts(counts, out_path)
        write_stats(stats, sample, outdir / f"{sample}.map_stats.tsv")
        log.info("Sample %s: %d reads assigned to %d genes (%d multi-mapped, %d tied) -> %s",
                 sample, stats["reads_assigned"], stats["genes_detected"],
                 stats["reads_multimapped"], stats["reads_tied"], out_path)
    finally:
        if args.keep_tmp:
            log.info("Intermediate files kept in %s", work)
        else:
            shutil.rmtree(work, ignore_errors=True)
    return 0


def _run(cmd, label):
    log.debug("Running: %s", " ".join(cmd))
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise AndromedaError(f"{label} failed (exit {res.returncode}):\n{res.stderr.decode(errors='replace')}")
    return res


def align(bowtie2, samtools, index, reads, hits_path, bam_path, work, *,
          threads, seed, opts, sort_mem, bowtie2_log):
    bt2_cmd = [bowtie2, "--seed", str(seed), "--threads", str(threads), *shlex.split(opts),
               "--sam-no-qname-trunc", "--no-unal", "-x", index, "-U", ",".join(map(str, reads))]
    sort_cmd = [samtools, "sort", "-@", str(max(threads - 1, 0)), "-m", sort_mem,
                "-T", str(work / "sorttmp"), "-o", str(bam_path), "-"]
    log.info("Aligning with bowtie2 (%d threads)", threads)
    log.debug("bowtie2: %s", " ".join(bt2_cmd))
    log.debug("sort: %s", " ".join(sort_cmd))

    sort_err = work / "samtools_sort.log"
    with open(bowtie2_log, "wb") as bt2_err, open(sort_err, "wb") as srt_err, \
            open(hits_path, "wb", buffering=1 << 20) as hits:
        bt2 = subprocess.Popen(bt2_cmd, stdout=subprocess.PIPE, stderr=bt2_err, bufsize=1 << 20)
        srt = subprocess.Popen(sort_cmd, stdin=subprocess.PIPE, stderr=srt_err, bufsize=1 << 20)
        broken = False
        try:
            for line in bt2.stdout:
                if not broken:
                    try:
                        srt.stdin.write(line)
                    except BrokenPipeError:
                        broken = True
                if line[:1] == b"@":
                    continue
                f = line.split(b"\t", 3)
                if f[2] != b"*":
                    hits.write(f[0] + b"\t" + f[2] + b"\n")
        finally:
            try:
                srt.stdin.close()
            except BrokenPipeError:
                broken = True
            bt2_rc = bt2.wait()
            srt_rc = srt.wait()

    if bt2_rc != 0:
        raise AndromedaError(f"bowtie2 failed (exit {bt2_rc}). See {bowtie2_log}:\n"
                             + Path(bowtie2_log).read_text(errors="replace")[-2000:])
    if srt_rc != 0 or broken:
        raise AndromedaError(f"samtools sort failed (exit {srt_rc}):\n"
                             + sort_err.read_text(errors="replace")[-2000:])


def read_coverage(path):
    """Gene -> percent of gene length covered, for genes with at least one read.

    Keys are bytes, to match the hits file without decoding every line."""
    cov = {}
    with open(path, "rb") as fh:
        for line in fh:
            if line[:1] == b"#":
                continue
            f = line.rstrip(b"\n").split(b"\t")
            if int(f[3]) > 0:  # numreads
                cov[f[0]] = float(f[5])  # coverage (%)
    return cov


def assign_reads(hits_path, coverage):
    """Assign each read to its best gene. Hits for a read must be consecutive.

    Best gene = highest percent coverage; ties -> alphabetically first gene ID.
    Returns (Counter gene->reads, stats dict)."""
    counts = Counter()
    n_reads = n_multi = n_tied = 0
    prev = best = None
    best_cov = -1.0
    n_genes_read = 0
    tied = False

    def close():
        nonlocal n_reads, n_multi, n_tied
        counts[best] += 1
        n_reads += 1
        if n_genes_read > 1:
            n_multi += 1
        if tied:
            n_tied += 1

    seen = set()
    with open(hits_path, "rb") as fh:
        for line in fh:
            q, g = line.rstrip(b"\n").split(b"\t")
            c = coverage.get(g, 0.0)
            if q != prev:
                if prev is not None:
                    close()
                prev, best, best_cov, tied = q, g, c, False
                seen = {g}
                n_genes_read = 1
                continue
            if g in seen:
                continue
            seen.add(g)
            n_genes_read += 1
            if c > best_cov:
                best, best_cov, tied = g, c, False
            elif c == best_cov:
                tied = True
                if g < best:
                    best = g
        if prev is not None:
            close()

    counts = Counter({k.decode(): v for k, v in counts.items()})
    stats = {
        "reads_assigned": n_reads,
        "reads_multimapped": n_multi,
        "reads_tied": n_tied,
        "genes_detected": len(counts),
    }
    return counts, stats


def write_counts(counts, path):
    items = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    tmp = Path(str(path) + ".partial")
    with open(tmp, "w") as fh:
        fh.write("Gene\tCount\n")
        for g, n in items:
            fh.write(f"{g}\t{n}\n")
    tmp.replace(path)


def write_stats(stats, sample, path):
    with open(path, "w") as fh:
        fh.write("sample\t" + "\t".join(stats) + "\n")
        fh.write(sample + "\t" + "\t".join(str(v) for v in stats.values()) + "\n")
