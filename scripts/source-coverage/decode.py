"""LLVM 22 wasm32 data records. Reject ambiguous pointers, names and counter shapes."""

import hashlib, struct, zlib, sys, re
from pathlib import Path


def decode(stem, buf):
    sections = {}
    for line in Path(stem + ".map").read_text().splitlines():
        fields = line.split()
        if len(fields) == 4 and fields[-1].startswith("__llvm_prf_"):
            sections[fields[-1][11:]] = int(fields[0], 16), int(fields[2], 16)

    def part(key):
        offset, length = sections[key]
        data = buf[offset : offset + length]
        assert len(data) == length
        return offset, data

    start, counters = part("cnts")
    base, records = part("data")
    _, symbols = part("names")
    pos = 0

    def leb():
        nonlocal pos
        x = n = 0
        while True:
            b = symbols[pos]
            pos += 1
            x |= (b & 127) << n
            if b < 128:
                return x
            n += 7

    names = {}
    while pos < len(symbols):
        if symbols[pos] == 0:
            pos += 1
            continue
        size = leb()
        zsize = leb()
        data = symbols[pos : pos + (zsize or size)]
        pos += zsize or size
        if zsize:
            data = zlib.decompress(data)
        assert len(data) == size
        for name in data.split(b"\1"):
            ref = int.from_bytes(hashlib.md5(name).digest()[:8], "little")
            assert names.setdefault(ref, name) == name
    assert len(records) % 48 == 0
    seen = set()
    for i in range(0, len(records), 48):
        ref, h, rel, bitmap, func, values, n = struct.unpack_from(
            "<QQiIIII", records, i
        )
        assert not bitmap and not values and n > 0 and ref in names, (i, n, ref)
        idx = (base + i + rel) - start
        assert 0 <= idx <= len(counters) - 8 * n and idx % 8 == 0, (
            i,
            idx,
            n,
            len(counters),
        )
        assert not seen.intersection(range(idx, idx + 8 * n, 8))
        seen.update(range(idx, idx + 8 * n, 8))
        yield names[ref].decode(), h, struct.unpack_from("<%dQ" % n, counters, idx)
    assert len(seen) * 8 == len(counters)


if __name__ == "__main__":
    for name, h, hits in decode(sys.argv[1], Path(sys.argv[2]).read_bytes()):
        print(name, h, len(hits), *hits, sep="\n", end="\n\n")
