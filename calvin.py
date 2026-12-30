"""Read the intensity layer of the checksum-pinned Calvin CEL files in this release."""

from datetime import date
import gzip
import struct
import numpy as np


def integer(data, offset):
    return struct.unpack_from(">I", data, offset)[0]


def field(header, name):
    key = ("affymetrix-" + name).encode("utf-16be")
    pos = header.index(struct.pack(">I", len(key)//2) + key) + 4 + len(key)
    length = integer(header, pos)
    return header[pos+4:pos+4+length]


def read_cel(path, chip, cols, rows):
    with gzip.open(path, "rb") as source:
        prefix = source.read(10)
        if prefix[:6] != b"\x3b\x01\x00\x00\x00\x01":
            raise ValueError(f"Unexpected Calvin header for {path.name}")
        group = integer(prefix, 6)
        header = prefix + source.read(group - 10 + 12)
        array = field(header, "array-type").decode("utf-16be").rstrip("\0")
        shape = tuple(integer(field(header, "cel-" + key), 0) for key in ("cols", "rows"))
        if array != chip or shape != (cols, rows):
            raise ValueError(f"Wrong chip or dimensions for {path.name}")
        day = date.fromisoformat(field(header, "scan-date").decode("utf-16be")[:10])
        # This release has a single group. Its first dataset has one float32 column.
        dataset = integer(header, group + 4)
        source.seek(dataset)
        start = integer(source.read(8), 0)
        schema = source.read(start - dataset - 8)
        label = struct.pack(">I", 9) + "Intensity".encode("utf-16be")
        if schema != (label + struct.pack(">II", 0, 1) + label
                      + struct.pack(">BII", 6, 4, rows*cols)):
            raise ValueError(f"Unrecognized intensity layer in {path.name}")
        raw = source.read(4 * rows * cols)
    intensities = np.frombuffer(raw, dtype=">f4", count=rows*cols)
    if not np.isfinite(intensities).all() or (intensities < 0).any():
        raise ValueError(f"Invalid intensity in {path.name}")
    return day.isoformat(), intensities
