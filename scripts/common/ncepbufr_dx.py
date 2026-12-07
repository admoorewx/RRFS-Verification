"""Pure-Python reader for NCEP BUFR files that carry their own embedded DX tables.

Written for the RRFS BUFR sounding files (rrfs.tHHz.bufrsnd.tar.gz members ``bufr.SSSSSS.YYYYMMDDHH``),
but it is generic for NCEP "DX table" BUFR as written by NCEPLIBS-bufr (edition 3, uncompressed,
one Table-A message type per message).

Why not eccodes: eccodes cannot use tables embedded in the file (NCEP local descriptors 0-63-xxx,
3-60-xxx, 3-61-xxx ...), and NCEPLIBS-bufr / py-ncepbufr are not on conda-forge for this env.

Supported:
  * Fortran-blocked or plain byte streams (we search for 'BUFR' ... '7777').
  * Table messages (data category 11) in the WMO "BUFR table in BUFR" layout that NCEPLIBS writes
    (Table A: 3+32+32 chars; Table B: 0-00-010..0-00-020 = 112 chars; Table D: 6+64 chars, 8-bit count,
    count x 6 chars).
  * Data messages: uncompressed; Table B (numeric and CCITT IA5), Table D sequences, fixed and delayed
    replication (0-31-000 1 bit, 0-31-001 8 bit, 0-31-002 16 bit), operators 2-01 (width), 2-02 (scale),
    2-06 (skip local descriptor).  Compressed messages raise NotImplementedError.

Output for each subset: an ordered list of (mnemonic, value) pairs, with replicated groups returned as lists
of such lists via ``decode_subset_tree``.  Missing values (all bits set) come back as None.
"""
from __future__ import annotations

import datetime as dt
from dataclasses import dataclass, field


@dataclass
class TabB:
    fxy: str
    mnem: str
    desc: str
    unit: str
    scale: int
    ref: int
    width: int


@dataclass
class TabD:
    fxy: str
    mnem: str
    desc: str
    seq: list = field(default_factory=list)  # list of fxy strings


class BitReader:
    __slots__ = ("buf", "pos", "nbits")

    def __init__(self, buf: bytes, pos_bits: int = 0):
        self.buf = buf
        self.pos = pos_bits
        self.nbits = len(buf) * 8

    def read(self, n: int) -> int:
        if n == 0:
            return 0
        p = self.pos
        if p + n > self.nbits:
            raise EOFError("read past end of section 4")
        b0 = p >> 3
        b1 = (p + n + 7) >> 3
        v = int.from_bytes(self.buf[b0:b1], "big")
        shift = (b1 << 3) - (p + n)
        self.pos = p + n
        return (v >> shift) & ((1 << n) - 1)

    def read_bytes(self, nchar: int) -> bytes:
        if self.pos % 8 == 0:
            b0 = self.pos >> 3
            self.pos += nchar * 8
            return self.buf[b0:b0 + nchar]
        return bytes(self.read(8) for _ in range(nchar))


def _fxy(b1: int, b2: int) -> str:
    f = b1 >> 6
    x = b1 & 0x3F
    return f"{f}{x:02d}{b2:03d}"


def split_messages(raw: bytes):
    """Yield raw BUFR messages (bytes) found in a byte stream (handles Fortran record markers)."""
    i = 0
    n = len(raw)
    while True:
        j = raw.find(b"BUFR", i)
        if j < 0 or j + 8 > n:
            return
        L = int.from_bytes(raw[j + 4:j + 7], "big")
        msg = raw[j:j + L]
        if len(msg) == L and msg.endswith(b"7777"):
            yield msg
            i = j + L
        else:
            i = j + 4


@dataclass
class Message:
    edition: int
    centre: int
    category: int
    subcategory: int
    reftime: dt.datetime | None
    nsubsets: int
    observed: bool
    compressed: bool
    descriptors: list
    sec4: bytes


def parse_sections(msg: bytes) -> Message:
    ed = msg[7]
    if ed != 3:
        raise NotImplementedError(f"BUFR edition {ed}")
    p = 8
    l1 = int.from_bytes(msg[p:p + 3], "big")
    s1 = msg[p:p + l1]
    centre = s1[5]
    has_s2 = bool(s1[7] & 0x80)
    cat = s1[8]
    sub = s1[9]
    yy, mm, dd, hh, mi = s1[12], s1[13], s1[14], s1[15], s1[16]
    reftime = None
    try:
        if mm:
            # edition-3 year of century; NCEPLIBS writes century in octet 18
            cent = s1[17] if l1 >= 18 and s1[17] else 21
            year = (cent - 1) * 100 + yy if yy != 0 or cent else 2000 + yy
            reftime = dt.datetime(year, mm, dd, hh, mi)
    except ValueError:
        reftime = None
    p += l1
    if has_s2:
        p += int.from_bytes(msg[p:p + 3], "big")
    l3 = int.from_bytes(msg[p:p + 3], "big")
    s3 = msg[p:p + l3]
    nsub = int.from_bytes(s3[4:6], "big")
    flag = s3[6]
    desc = [_fxy(s3[k], s3[k + 1]) for k in range(7, l3 - 1, 2)]
    p += l3
    l4 = int.from_bytes(msg[p:p + 3], "big")
    s4 = msg[p + 4:p + l4]
    return Message(ed, centre, cat, sub, reftime, nsub, bool(flag & 0x80), bool(flag & 0x40), desc, s4)


class DXTables:
    def __init__(self):
        self.A: dict[str, tuple[str, str]] = {}  # fxy(3-63-yyy style) -> (mnem, desc)
        self.B: dict[str, TabB] = {}
        self.D: dict[str, TabD] = {}

    def add_table_message(self, m: Message):
        s = m.sec4
        k = 0
        na = s[k]; k += 1
        for _ in range(na):
            ent = s[k:k + 67].decode("ascii", "replace"); k += 67
            mnem = ent[3:11].strip()
            # Table A message type number (e.g. '241') maps to sequence 3-63-241 / the D entry of the same mnemonic
            self.A[ent[:3]] = (mnem, ent[11:].strip())
        nb = s[k]; k += 1
        for _ in range(nb):
            e = s[k:k + 112].decode("ascii", "replace"); k += 112
            fxy = e[0:6]
            name = e[6:70]
            unit = e[70:94].strip()
            scale = int(e[94:98].replace(" ", ""))
            ref = int(e[98:109].replace(" ", ""))
            width = int(e[109:112])
            self.B[fxy] = TabB(fxy, name[:8].strip(), name[8:].strip(), unit, scale, ref, width)
        nd = s[k]; k += 1
        for _ in range(nd):
            e = s[k:k + 70].decode("ascii", "replace"); k += 70
            fxy = e[0:6]
            cnt = s[k]; k += 1
            seq = [s[k + 6 * i:k + 6 * i + 6].decode("ascii") for i in range(cnt)]
            k += 6 * cnt
            self.D[fxy] = TabD(fxy, e[6:14].strip(), e[14:].strip(), seq)

    def mnem(self, fxy: str) -> str:
        if fxy in self.B:
            return self.B[fxy].mnem
        if fxy in self.D:
            return self.D[fxy].mnem
        return fxy


class SubsetDecoder:
    """Decode one subset of an uncompressed message into a nested tree.

    The tree is a list of nodes; a node is (mnemonic, value) for an element, or
    (mnemonic_of_replicated_group, [list_of_replications]) where each replication is itself a list of nodes.
    Sequences (Table D) are flattened into their parent, except the replicated content, which is nested.
    """

    def __init__(self, tables: DXTables):
        self.t = tables

    def decode(self, br: BitReader, descriptors: list) -> list:
        self.dw = 0
        self.ds = 0
        out: list = []
        self._seq(br, list(descriptors), out)
        return out

    def _elem(self, br: BitReader, fxy: str):
        b = self.t.B.get(fxy)
        if b is None:
            raise KeyError(f"descriptor {fxy} not in Table B")
        if b.unit.startswith("CCITT"):
            raw = br.read_bytes(b.width // 8)
            if all(c == 0xFF for c in raw):
                return b.mnem, None
            return b.mnem, raw.decode("ascii", "replace").strip()
        w = b.width + self.dw if not fxy.startswith("031") else b.width
        v = br.read(w)
        if v == (1 << w) - 1 and w > 1:
            return b.mnem, None
        sc = b.scale + self.ds if not fxy.startswith("031") else b.scale
        val = (v + b.ref) / (10 ** sc) if sc else (v + b.ref)
        return b.mnem, val

    def _rep(self, br, body: list, nrep: int, out: list):
        name = self.t.mnem(body[0]) if len(body) == 1 else "+".join(self.t.mnem(b) for b in body)
        reps = []
        for _ in range(nrep):
            sub: list = []
            self._seq(br, body, sub)
            reps.append(sub)
        out.append((name, reps))

    def _seq(self, br, desc: list, out: list):
        i = 0
        n = len(desc)
        while i < n:
            d = desc[i]
            f = d[0]
            if f == "0":
                out.append(self._elem(br, d))
                i += 1
            elif f == "3":
                td = self.t.D.get(d)
                if td is None:
                    raise KeyError(f"sequence {d} not in Table D")
                if len(td.seq) == 2 and td.seq[0][0] == "1" and td.seq[0][3:] == "000":
                    # NCEP "DRPxxx" sequence = (1-XX-000, count descriptor); it replicates the NEXT
                    # XX descriptors of the parent sequence.
                    x = int(td.seq[0][1:3])
                    rep_d = td.seq[1]
                    width = self.t.B[rep_d].width
                    nrep = br.read(width)
                    body = desc[i + 1:i + 1 + x]
                    i += 1 + x
                    self._rep(br, body, nrep, out)
                    continue
                self._seq(br, td.seq, out)
                i += 1
            elif f == "1":
                x = int(d[1:3])
                y = int(d[3:6])
                if y == 0:
                    rep_d = desc[i + 1]
                    width = {"031000": 1, "031001": 8, "031002": 16}.get(rep_d)
                    if width is None:
                        width = self.t.B[rep_d].width
                    nrep = br.read(width)
                    body = desc[i + 2:i + 2 + x]
                    i += 2 + x
                else:
                    nrep = y
                    body = desc[i + 1:i + 1 + x]
                    i += 1 + x
                self._rep(br, body, nrep, out)
            elif f == "2":
                x = int(d[1:3])
                y = int(d[3:6])
                if x == 1:
                    self.dw = 0 if y == 0 else y - 128
                elif x == 2:
                    self.ds = 0 if y == 0 else y - 128
                elif x == 6:
                    # skip next descriptor (local, Y bits)
                    br.read(y)
                    i += 1
                elif x == 5:
                    br.read_bytes(y)
                else:
                    raise NotImplementedError(f"operator {d}")
                i += 1
            else:
                raise ValueError(d)


def read_file(raw: bytes, tables: DXTables | None = None, max_data_messages: int | None = None):
    """Return (tables, list of (Message, list_of_subset_trees)) for an NCEP DX BUFR byte stream."""
    tables = tables or DXTables()
    out = []
    dec = SubsetDecoder(tables)
    for msg in split_messages(raw):
        if max_data_messages is not None and len(out) >= max_data_messages:
            break
        m = parse_sections(msg)
        if m.category == 11:
            tables.add_table_message(m)
            continue
        if m.nsubsets == 0:
            continue
        if m.compressed:
            raise NotImplementedError("compressed BUFR")
        br = BitReader(m.sec4)
        subsets = []
        for _ in range(m.nsubsets):
            start = br.pos
            tree = dec.decode(br, m.descriptors)
            # NCEPLIBS writes BYTCNT first and pads each subset to a byte boundary (BITPAD)
            if tree and tree[0][0] == "BYTCNT" and tree[0][1]:
                br.pos = start + int(tree[0][1]) * 8
            subsets.append(tree)
        out.append((m, subsets))
    return tables, out
