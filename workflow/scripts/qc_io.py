"""Readers and writers shared by the scripts that keep the tools' reports and
write the QC tables.

Standard library only, so the scripts run in the Snakemake environment and in
the unit tests.

- write_text(), copy_file() and gzip_file() write a file under a temporary
  name and rename it, so a failed job leaves no half-written output.
  gzip_file() writes gzip with no file name and a time stamp of 0, so the same
  text gives the same bytes on every run with one zlib.
- vcf_records() reads a VCF, plain or compressed with gzip or bgzip.
"""

from contextlib import contextmanager
import io
import gzip
import os
import shutil
import tempfile

# Compression level of gzip_file(), gzip's own default
GZIP_LEVEL = 6


def _temporary(path):
    folder = os.path.dirname(os.path.abspath(path))
    os.makedirs(folder, exist_ok=True)
    handle, temporary = tempfile.mkstemp(
        dir=folder, prefix="." + os.path.basename(path) + "."
    )
    os.close(handle)
    return temporary


def write_text(path, lines):
    """Write lines, each ending in a line feed, to path as UTF-8."""
    temporary = _temporary(path)
    try:
        with open(temporary, "w", encoding="utf-8", newline="\n") as handle:
            for line in lines:
                handle.write(line + "\n")
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise


def copy_file(source, path):
    """Copy source to path byte for byte."""
    temporary = _temporary(path)
    try:
        shutil.copyfile(source, temporary)
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise


def gzip_file(source, path):
    """Compress source to path, bytes unchanged, with no file name and a time
    stamp of 0 in the gzip header."""
    temporary = _temporary(path)
    try:
        with open(source, "rb") as text, open(temporary, "wb") as raw:
            with gzip.GzipFile(
                filename="", mode="wb", fileobj=raw, compresslevel=GZIP_LEVEL, mtime=0
            ) as handle:
                shutil.copyfileobj(text, handle, 1 << 20)
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise


def _bgzf_or_gzip(path):
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def _open_vcf(path):
    if _bgzf_or_gzip(path):
        return gzip.open(path, "rb")
    return open(path, "rb")


def vcf_records(path, n_fields=5):
    """Read a VCF and return (samples, records): the sample names of the
    #CHROM line and the first n_fields fields of every record, as text."""
    samples = None
    records = []
    with _open_vcf(path) as handle:
        for line in handle:
            if line.startswith(b"##"):
                continue
            if line.startswith(b"#"):
                samples = line.rstrip(b"\n").decode("utf-8").split("\t")[9:]
                continue
            fields = line.split(b"\t", n_fields)[:n_fields]
            records.append(tuple(f.decode("utf-8") for f in fields))
    if samples is None:
        raise ValueError(f"{path}: no #CHROM header line")
    return samples, records


@contextmanager
def deterministic_text_gzip(path):
    """Write UTF-8 TSV text with reproducible gzip metadata."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=3, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                yield stream
