"""Readers and writers shared by the scripts that keep the tools' reports and
write the QC tables.

Standard library only, so the scripts run in the Snakemake environment and in
the unit tests.

- write_text() and write_gzip() write a file under a temporary name and rename
  it, so a failed job leaves no half-written output. write_gzip() writes gzip
  with no file name and a time stamp of 0, so the same text gives the same
  bytes on every run with one zlib.
- csi_record_count() reads the record count that bcftools index stores in a
  CSI index, the number bcftools index -n prints.
- vcf_records() and vcf_record_count() read a VCF, plain or compressed with
  gzip or bgzip.
"""

from contextlib import contextmanager
import io
import gzip
import os
import shutil
import struct
import tempfile
from collections import deque

# Compression level of write_gzip(), gzip's own default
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


def write_gzip(path, lines):
    """Write lines, each ending in a line feed, to path as gzip-compressed
    UTF-8, with no file name and a time stamp of 0 in the gzip header."""
    temporary = _temporary(path)
    try:
        with open(temporary, "wb") as raw:
            with gzip.GzipFile(
                filename="", mode="wb", fileobj=raw, compresslevel=GZIP_LEVEL, mtime=0
            ) as handle:
                for line in lines:
                    handle.write((line + "\n").encode("utf-8"))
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
    """Compress source to path with write_gzip()'s header, bytes unchanged."""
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


def open_text(path):
    """Open a text file for reading, decompressing a name ending in .gz."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="\n")
    return open(path, encoding="utf-8", newline="\n")


def read_rows(path, skip_prefix=None):
    """Return the tab-separated fields of each line of a text file, leaving
    out the lines that start with skip_prefix."""
    rows = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if skip_prefix is not None and line.startswith(skip_prefix):
                continue
            rows.append(line.split("\t"))
    return rows


def read_bim(path):
    """Return (chromosome, variant id, position) for each line of a PLINK
    .bim file, whose columns are separated by tabs or spaces."""
    variants = []
    with open_text(path) as handle:
        for line in handle:
            fields = line.split()
            if fields:
                variants.append((fields[0], fields[1], fields[3]))
    return variants


def read_pvar_ids(path):
    """Return the ID column of a PLINK 2 .pvar file, in file order."""
    ids = []
    column = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                column = fields.index("ID")
                continue
            ids.append(fields[column])
    if column is None and ids == []:
        raise ValueError(f"{path}: no #CHROM header line")
    return ids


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


def vcf_record_count(path):
    """Count the records of a VCF without an index: its lines after the
    header lines, which come first and start with #."""
    n_records = 0
    with _open_vcf(path) as handle:
        for line in handle:
            if not line.startswith(b"#"):
                n_records = 1
                break
        while True:
            block = handle.read(1 << 22)
            if not block:
                break
            n_records += block.count(b"\n")
    return n_records


def csi_record_count(path):
    """Return the number of records a CSI index (.csi, as bcftools index
    writes it) holds, summed over its sequences: what bcftools index -n prints.

    htslib stores, for each sequence with records, a pseudo-bin numbered one
    above the last real bin of the index's depth. Its second chunk holds the
    sequence's mapped and unmapped record counts instead of file offsets.
    """
    with open(path, "rb") as handle:
        # BGZF is a series of gzip members, which gzip.decompress joins
        data = gzip.decompress(handle.read())
    if data[:4] != b"CSI\x01":
        raise ValueError(f"{path}: not a CSI index")
    offset = 4
    _min_shift, depth, l_aux = struct.unpack_from("<iii", data, offset)
    offset += 12 + l_aux
    (n_ref,) = struct.unpack_from("<i", data, offset)
    offset += 4
    pseudo_bin = ((1 << (3 * depth + 3)) - 1) // 7 + 1
    total = 0
    for _ in range(n_ref):
        (n_bin,) = struct.unpack_from("<i", data, offset)
        offset += 4
        for _ in range(n_bin):
            bin_number, _, n_chunk = struct.unpack_from("<IQi", data, offset)
            offset += 16
            chunks = struct.unpack_from("<" + "QQ" * n_chunk, data, offset)
            offset += 16 * n_chunk
            if bin_number == pseudo_bin:
                total += chunks[2]
    return total


def id_update_map(path):
    """Read GenotypeHarmonizer's _idUpdates.txt (header chr, pos, originalId,
    newId) into a dict from (chr, pos, newId) to the original ids, in file
    order. Two probe sets that met one reference variant share a key."""
    updates = {}
    with open_text(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if header != ["chr", "pos", "originalId", "newId"]:
            raise ValueError(f"{path}: unexpected header {header}")
        for line in handle:
            chrom, pos, original, new = line.rstrip("\n").split("\t")
            updates.setdefault((chrom, pos, new), []).append(original)
    return updates


class IdMapper:
    """Turn the ids of GenotypeHarmonizer's output back into probe set ids.

    Walk the records of one file in order and call original() for each: a
    key the update file lists gives its original ids in file order, and any
    other id is already the probe set's own.
    """

    def __init__(self, updates):
        self._queues = {key: deque(ids) for key, ids in updates.items()}

    def original(self, chrom, pos, variant_id):
        queue = self._queues.get((chrom, pos, variant_id))
        if queue:
            return queue.popleft()
        return variant_id


@contextmanager
def deterministic_text_gzip(path):
    """Write UTF-8 TSV text with reproducible gzip metadata."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=3, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                yield stream
