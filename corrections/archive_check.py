"""Reproduce two reporting checks on the archived statistical records.

Run from a checkout with Python 3, numpy, pandas and h5py. The byte ranges
in archive_ranges.csv total about 70 MB. To use a local copy of the ranges,
set ARCHIVE_CACHE to a directory containing the files named in the manifest.
Only aggregate statistics are exported. No study notebook or model is run.
"""

import csv
import hashlib
import io
import os
from pathlib import Path
import pickletools
import struct
import urllib.request
import zlib

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "Notebooks" / "Figure_8" / "Figure_8bc"
with (HERE / "archive_ranges.csv").open() as manifest:
    RANGES = {row["file"]: row for row in csv.DictReader(manifest)}


def read_range(name):
    info = RANGES[name]
    start, end = (int(info[x + "_inclusive"]) for x in ("start", "end"))
    length = end - start + 1
    if os.environ.get("ARCHIVE_CACHE"):
        data = (Path(os.environ["ARCHIVE_CACHE"]) / name).read_bytes()
    else:
        req = urllib.request.Request(info["url"], headers={
            "Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"
        })
        with urllib.request.urlopen(req, timeout=120) as response:
            if response.status != 206:
                raise IOError(f"Expected a partial response for {name}")
            data = response.read(length + 1)
    if len(data) != length or hashlib.sha256(data).hexdigest() != info["sha256"]:
        raise ValueError(f"Unexpected archive bytes for {name}")
    return start, data


class MetadataFile(io.RawIOBase):
    """Read just the cached intervals. Fail on any request beyond them."""

    def __init__(self, number):
        self.size = (2511800409, 37279180)[number]
        self.pos = 0
        self.parts = [read_range(f) for f in RANGES if f.startswith(f"table{number}_")]

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        return self.pos

    def readable(self):
        return True

    def seekable(self):
        return True

    def readinto(self, buffer):
        result = bytearray()
        while len(result) < len(buffer):
            for start, data in self.parts:
                i = self.pos - start
                if 0 <= i < len(data):
                    piece = data[i:i + len(buffer) - len(result)]
                    result.extend(piece)
                    self.pos += len(piece)
                    break
            else:
                raise IOError(f"Unlisted metadata range at {self.pos}")
        buffer[:] = result
        return len(result)


def row_metadata():
    def column(obs, name):
        field = obs[name]
        if isinstance(field, h5py.Dataset):
            return field[:]
        codes = field["codes"][:]
        assert (codes >= 0).all()
        return field["categories"][:][codes]

    def keys(obs):
        return [a + b for a, b in zip(column(obs, "sample_barcode"), column(obs, "barcode"))]

    with h5py.File(MetadataFile(0), "r") as table:
        obs = table["obs"]
        a = keys(obs)
        labels = np.column_stack([obs[name + "/codes"][:] for name in
                                  ("donor_animal", "dpi_clean_merged")])
        assert (labels >= 0).all()
    with h5py.File(MetadataFile(1), "r") as table:
        b = keys(table["obs"])
    common = set(a).intersection(b)
    assert len(set(a)) == len(a) and len(set(b)) == len(b)
    assert len(common) == 200714
    assert [k for k in a if k in common] == [k for k in b if k in common]
    return {k: i for i, k in enumerate(a) if k in common}, labels


def record(number):
    # These six byte ranges start at ZIP local file headers. Restrict parsing
    # to their known layout. Do not unpickle or execute the archived files.
    _, part = read_range(f"sample{number}.bin")
    assert part[:4] == b"PK\x03\x04"
    n, extra = struct.unpack_from("<HH", part, 26)
    prefix = "supp_viruses_hv_genes_halfM_cov_donor_time_l2_equalprop_"
    name = part[30:30+n].decode()
    assert name.startswith(prefix) and name.endswith(".pickle")
    seed = int(name[len(prefix):-len(".pickle")])
    blob = zlib.decompressobj(-15).decompress(part[30+n+extra:], 8_000_000)
    marker = b"\x8c\x07weights\x94h\x04(\x96"
    i = blob.index(marker) + len(marker)
    size, = struct.unpack_from("<Q", blob, i)
    assert size == 58 * 2852 * 8
    end = i + 8 + size
    assert b"\x4b\x3a\x4d\x24\x0b" in blob[end:end+32]
    fields = np.frombuffer(blob[i+8:end], "<f8").reshape(58, 2852)
    return seed, blob, fields


def groups(blob, index):
    # Only inspect literals and memo references. The archive records the
    # training membership three times. Require all three copies to agree.
    sizes = np.frombuffer(blob[76:540], "<f8")
    assert np.array_equal(sizes, sizes.astype(int))
    memo, lists, previous = [], [], None
    for op, arg, _ in pickletools.genops(blob):
        if arg == "weights":
            break
        row = None
        if op.name == "EMPTY_LIST":
            lists.append([])
        elif op.name == "SHORT_BINUNICODE" and len(arg) == 28:
            row = index.get(arg.encode())
        elif op.name in ("BINGET", "LONG_BINGET"):
            row = memo[arg]
        elif op.name == "MEMOIZE":
            memo.append(previous)
        previous = row
        if row is not None:
            lists[-1].append(row)
    active = [a for a in lists if a]
    assert len(active) == 3 * len(sizes) == 174
    for n, a, b, c in zip(sizes.astype(int), active[::3], active[1::3], active[2::3]):
        assert a == b == c and len(set(a)) == len(a) == n and n % 2 == 0
        yield np.array(a)


def check_fields(x):
    # Locate each series independently by matching all its published means
    # and SDs. Check whether replacing the intercept by the last gene changes
    # the denominator used in the paper, in each run and for every series.
    old = pd.read_csv(SOURCE / "logreg_hv_gene_weights.csv")
    g = len(old)
    assert g == old.iloc[:, 0].nunique() == 2822 and old.shape[1] == 28
    original, relabelled = x[:, :, :g], x[:, :, 1:g+1]
    denom = original.max(axis=2, keepdims=True)
    assert np.array_equal(denom, relabelled.max(axis=2, keepdims=True))
    first, second = original / denom, relabelled / denom
    means, sds = first.mean(axis=0), first.std(axis=0)
    other_means, other_sds = second.mean(axis=0), second.std(axis=0)
    rows = []
    for j in range(0, 28, 4):
        assert old.iloc[:, j].equals(old.iloc[:, 0])
        label = old.columns[j].split()[0]
        a, b = old.iloc[:, j+1].to_numpy(), old.iloc[:, j+2].to_numpy()
        error = np.maximum(abs(means - a), abs(sds - b)).max(axis=1)
        other_error = np.maximum(abs(other_means - a), abs(other_sds - b)).max(axis=1)
        match, = np.flatnonzero(error < 1e-10)
        assert other_error.min() > 1e-10
        rows.append([label, match, g, error[match], other_error.min(),
                     other_means[match, -1], other_sds[match, -1]])
    result = pd.DataFrame(rows, columns=[
        "series", "series_index", "pairs", "max_abs_error_including_intercept",
        "min_max_abs_error_excluding_intercept", "last_gene_mean", "last_gene_sd"
    ])
    assert result.series_index.nunique() == 7
    return result


def main():
    index, labels = row_metadata()
    records, rows = [], []
    for number in range(18, 24):
        seed, blob, fields = record(number)
        records.append(fields)
        for j, a in enumerate(groups(blob, index)):
            # Compare original row order within each class to original
            # row order across the two classes (lines 272–291 of the script).
            n = len(a)
            grouped = np.r_[np.sort(a[:n//2]), np.sort(a[n//2:])]
            original = np.sort(a)
            changed = labels[grouped] != labels[original]
            rows.append([seed, j, n, (grouped != original).sum(),
                         *changed.sum(axis=0), changed.any(axis=1).sum()])
    counts = pd.DataFrame(rows, columns=[
        "seed", "series_index", "assignments", "different_row",
        "different_donor", "different_time", "either"
    ])
    assert counts.shape == (348, 7) and counts.seed.nunique() == 6
    checks = check_fields(np.stack(records))
    counts.to_csv(HERE / "training_rows.csv", index=False)
    checks.to_csv(HERE / "archive_check.csv", index=False)
    print(counts.iloc[:, 2:].sum())
    print("Mean and SD pairs checked:", checks.pairs.sum())


if __name__ == "__main__":
    main()
