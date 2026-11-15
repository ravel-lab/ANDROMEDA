"""ANDROMEDA init: download a database release and build its bowtie2 index.

Steps
-----
1. Download the release files (gene FASTA + annotation tables) into the
   database folder, from a Figshare article (--figshare) or direct links
   (--url). Files already present with the right checksum are skipped, so an
   interrupted run can simply be restarted. With --skip-download, the files
   already in the folder are used.
2. Build the bowtie2 index from the FASTA (skipped if it already exists,
   unless --force): bowtie2-build --seed <SEED> --threads <N> <FASTA> <PREFIX>
3. Write andromeda_db.json, naming the index and the annotation tables, so
   that every other command only needs --db <FOLDER>.
"""

import datetime
import hashlib
import json
import os
import re
import subprocess
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import unquote, urlparse

from . import __version__
from .db import MANIFEST_NAME, _find_one, index_exists, load_database
from .utils import AndromedaError, log, require_executable

FIGSHARE_API = os.environ.get("ANDROMEDA_FIGSHARE_API", "https://api.figshare.com/v2")
# Figshare article of the public ANDROMEDA release. Set this once it is published,
# so that `ANDROMEDA init -o DIR` works with no source arguments.
DEFAULT_FIGSHARE_ARTICLE = None

FASTA_SUFFIXES = (".fasta", ".fa", ".fna", ".ffn", ".fasta.gz", ".fa.gz", ".fna.gz", ".ffn.gz")
CHUNK = 8 * 1024 * 1024


def add_arguments(p):
    p.add_argument("-o", "--db", required=True, metavar="DIR",
                   help="Database folder to create or complete. Use this same folder as --db "
                        "in the other commands.")
    src = p.add_argument_group("source (choose one)")
    src.add_argument("--figshare", metavar="ID|URL",
                     help="Figshare article ID or article URL to download all release files from."
                          + ("" if DEFAULT_FIGSHARE_ARTICLE is None
                             else f" Default: {DEFAULT_FIGSHARE_ARTICLE}."))
    src.add_argument("--figshare-version", type=int, metavar="N",
                     help="Specific version of the Figshare article (default: latest).")
    src.add_argument("--url", nargs="+", metavar="URL",
                     help="Direct download link(s) for the release files (any host).")
    src.add_argument("--skip-download", action="store_true",
                     help="Download nothing; build the index and manifest from files already in the folder.")
    src.add_argument("--token", default=os.environ.get("FIGSHARE_TOKEN"), metavar="TOKEN",
                     help="Figshare personal token, for private (unpublished) articles "
                          "(default: $FIGSHARE_TOKEN).")

    b = p.add_argument_group("index")
    b.add_argument("--fasta", metavar="FILE",
                   help="Gene FASTA file name in the folder, if there is more than one.")
    b.add_argument("--index-name", default="ANDROMEDA_INDEX", metavar="PREFIX",
                   help="Name of the bowtie2 index inside the folder (default: ANDROMEDA_INDEX).")
    b.add_argument("-t", "--threads", type=int, default=8, help="Threads for bowtie2-build (default: 8).")
    b.add_argument("--seed", type=int, default=999, help="bowtie2-build random seed (default: 999).")
    b.add_argument("--bowtie2-build", metavar="PATH", help="bowtie2-build executable (default: from PATH).")
    p.add_argument("--db-version", metavar="LABEL",
                   help="Version label recorded in the manifest and in compiled .h5ad files "
                        "(default: the Figshare article version, or the folder name).")
    p.add_argument("-f", "--force", action="store_true",
                   help="Re-download files that are already present and rebuild an existing index.")


# ── downloading ──────────────────────────────────────────────────────────────
def _request(url, token=None):
    headers = {"User-Agent": f"ANDROMEDA/{__version__}"}
    if token:
        headers["Authorization"] = f"token {token}"
    return urllib.request.Request(url, headers=headers)


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def _human(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.1f} {unit}"
        n /= 1024


def download(url, dest, md5=None, size=None, token=None, force=False, retries=3):
    """Download url -> dest, verifying md5 (if given). Skips a file that is already complete."""
    dest = Path(dest)
    if dest.exists() and not force:
        if md5 and _md5(dest) == md5:
            log.info("  %s already present (checksum OK), skipping", dest.name)
            return
        if not md5 and size is not None and dest.stat().st_size == size:
            log.info("  %s already present (size OK), skipping", dest.name)
            return
        if not md5 and size is None:
            log.info("  %s already present, skipping (use --force to re-download)", dest.name)
            return
        log.info("  %s is present but incomplete or changed; downloading again", dest.name)

    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, retries + 1):
        try:
            h = hashlib.md5()
            done, last_log = 0, time.time()
            with urllib.request.urlopen(_request(url, token), timeout=120) as resp, open(part, "wb") as out:
                total = size or int(resp.headers.get("Content-Length") or 0) or None
                log.info("  downloading %s%s", dest.name, f" ({_human(total)})" if total else "")
                for block in iter(lambda: resp.read(CHUNK), b""):
                    out.write(block)
                    h.update(block)
                    done += len(block)
                    if time.time() - last_log > 30:
                        pct = f" ({100 * done / total:.0f}%)" if total else ""
                        log.info("    %s: %s%s", dest.name, _human(done), pct)
                        last_log = time.time()
            if md5 and h.hexdigest() != md5:
                raise AndromedaError(f"Checksum mismatch for {dest.name} "
                                     f"(expected {md5}, got {h.hexdigest()}).")
            part.replace(dest)
            log.info("  %s done%s", dest.name, " (checksum OK)" if md5 else "")
            return
        except (urllib.error.URLError, TimeoutError, ConnectionError, AndromedaError) as e:
            if attempt == retries:
                part.unlink(missing_ok=True)
                if isinstance(e, AndromedaError):
                    raise
                raise AndromedaError(f"Download of {dest.name} failed after {retries} attempts: {e}")
            log.warning("  %s: attempt %d failed (%s); retrying", dest.name, attempt, e)
            time.sleep(5 * attempt)


def parse_figshare_id(value):
    """Article ID (and version, if in the URL) from an ID or a figshare.com article URL."""
    v = str(value).strip()
    if v.isdigit():
        return int(v), None
    m = re.search(r"/articles/(?:[^/]+/)*?(\d{5,})(?:/(\d{1,3}))?/?(?:[?#].*)?$", v)
    if not m:
        raise AndromedaError(f"Could not find a Figshare article ID in '{value}'.")
    return int(m.group(1)), (int(m.group(2)) if m.group(2) else None)


def figshare_files(article, version=None, token=None):
    """Return (files, version) for a Figshare article. files: list of dicts name/url/md5/size."""
    if token:
        url = f"{FIGSHARE_API}/account/articles/{article}"
    elif version:
        url = f"{FIGSHARE_API}/articles/{article}/versions/{version}"
    else:
        url = f"{FIGSHARE_API}/articles/{article}"
    log.info("Fetching Figshare article %s%s", article, f" version {version}" if version else "")
    try:
        with urllib.request.urlopen(_request(url, token), timeout=60) as resp:
            meta = json.load(resp)
    except urllib.error.HTTPError as e:
        hint = " If the article is private, pass --token." if e.code in (403, 404) and not token else ""
        raise AndromedaError(f"Figshare request failed ({e.code} {e.reason}) for {url}.{hint}")
    except urllib.error.URLError as e:
        raise AndromedaError(f"Could not reach Figshare ({e.reason}).")

    files = []
    for f in meta.get("files", []):
        name = Path(f["name"]).name
        md5 = f.get("computed_md5") or f.get("supplied_md5") or None
        files.append({"name": name, "url": f["download_url"], "md5": md5, "size": f.get("size")})
    if not files:
        raise AndromedaError(f"Figshare article {article} has no files.")
    log.info("  '%s': %d files", meta.get("title", article), len(files))
    return files, meta.get("version")


def url_filename(url):
    name = Path(unquote(urlparse(url).path)).name
    if not name:
        raise AndromedaError(f"Cannot work out a file name from URL '{url}'.")
    return name


# ── index + manifest ─────────────────────────────────────────────────────────
def find_fasta(folder, name=None):
    if name:
        p = folder / name
        if not p.exists():
            raise AndromedaError(f"FASTA file not found in {folder}: {name}")
        return p
    hits = sorted(p for p in folder.iterdir() if p.is_file() and p.name.lower().endswith(FASTA_SUFFIXES))
    if not hits:
        raise AndromedaError(f"No gene FASTA file (.fasta/.fa/.fna, optionally .gz) found in {folder}.")
    if len(hits) > 1:
        raise AndromedaError(f"Several FASTA files in {folder}: {[h.name for h in hits]}. Choose one with --fasta.")
    return hits[0]


def build_index(bowtie2_build, fasta, prefix, threads, seed, log_path):
    cmd = [bowtie2_build, "--seed", str(seed), "--threads", str(threads), str(fasta), str(prefix)]
    log.info("Building bowtie2 index %s from %s (%d threads); this can take hours for the full catalog",
             Path(prefix).name, fasta.name, threads)
    log.debug("Running: %s", " ".join(cmd))
    t = time.time()
    with open(log_path, "wb") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        tail = Path(log_path).read_text(errors="replace")[-2000:]
        raise AndromedaError(f"bowtie2-build failed (exit {rc}). See {log_path}:\n{tail}")
    log.info("Index built in %.1f min", (time.time() - t) / 60)


def write_manifest(folder, index_name, fasta, version, source):
    def name(p):
        return p.name if p else None

    lengths = _find_one(folder, ["GENE_LENGTH"], "gene length")
    taxa = _find_one(folder, ["GENE_TAXA"], "gene taxonomy")
    functions = _find_one(folder, ["FUNCTION", "emapper", "eggnog"], "functional annotation")
    for label, p in [("gene length", lengths), ("gene taxonomy", taxa), ("functional annotation", functions)]:
        if p is None:
            log.warning("No %s table found in %s; add it to the manifest by hand if it has another name.",
                        label, folder)
    manifest = {
        "version": version,
        "index": index_name,
        "gene_lengths": name(lengths),
        "gene_taxa": name(taxa),
        "gene_functions": name(functions),
        "fasta": fasta.name,
        "source": source,
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "andromeda_version": __version__,
    }
    path = folder / MANIFEST_NAME
    with open(path, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")
    log.info("Wrote %s", path)


def run(args):
    folder = Path(args.db).expanduser().resolve()
    folder.mkdir(parents=True, exist_ok=True)
    bowtie2_build = require_executable("bowtie2-build", args.bowtie2_build)

    sources = [bool(args.figshare), bool(args.url), args.skip_download]
    if sum(sources) > 1:
        raise AndromedaError("Choose only one of --figshare, --url or --skip-download.")
    figshare = args.figshare or (DEFAULT_FIGSHARE_ARTICLE if not any(sources) else None)
    if not any(sources) and figshare is None:
        raise AndromedaError("No download location given. Use --figshare <ID|URL>, --url <LINK ...>, "
                             "or --skip-download to use files already in the folder.")

    version, source = args.db_version, {"type": "local"}
    if figshare:
        article, url_version = parse_figshare_id(figshare)
        files, fs_version = figshare_files(article, args.figshare_version or url_version, args.token)
        for f in files:
            download(f["url"], folder / f["name"], md5=f["md5"], size=f["size"],
                     token=args.token, force=args.force)
        source = {"type": "figshare", "article": article, "version": fs_version}
        version = version or (f"figshare-{article}-v{fs_version}" if fs_version else f"figshare-{article}")
    elif args.url:
        names = [url_filename(u) for u in args.url]
        dupes = sorted({n for n in names if names.count(n) > 1})
        if dupes:
            raise AndromedaError(f"Several URLs give the same file name: {', '.join(dupes)}")
        for u, n in zip(args.url, names):
            download(u, folder / n, force=args.force)
        source = {"type": "url", "urls": list(args.url)}
    version = version or folder.name

    fasta = find_fasta(folder, args.fasta)
    prefix = folder / args.index_name
    if index_exists(str(prefix)) and not args.force:
        log.info("Index %s already exists; skipping build (use --force to rebuild)", args.index_name)
    else:
        build_index(bowtie2_build, fasta, prefix, args.threads, args.seed, folder / "bowtie2-build.log")

    write_manifest(folder, args.index_name, fasta, version, source)

    db = load_database(folder)
    log.info("Database ready: %s (version %s)", folder, db.version)
    log.info("Use it with: ANDROMEDA map ... --db %s", folder)
    return 0
