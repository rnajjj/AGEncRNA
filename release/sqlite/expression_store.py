"""Lossless gene-oriented sparse expression blocks in a read-only SQLite file.

Each block contains little-endian uint32 cell ordinals followed by float64
RNA data values, compressed with zlib. All genes, including zero genes, exist.
Zero is inferred only for a validated cell and an existing gene.
"""
from array import array
from contextlib import closing
import math
from pathlib import Path
import sqlite3
import sys
import zlib


def create_schema(db, cells):
    db.executescript('''
        CREATE TABLE expression_cell (ordinal INTEGER PRIMARY KEY, cell_id TEXT NOT NULL UNIQUE);
        CREATE TABLE expression_gene (name TEXT PRIMARY KEY, nnz INTEGER NOT NULL, payload BLOB NOT NULL);
    ''')
    db.executemany('INSERT INTO expression_cell VALUES (?,?)', enumerate(cells))


def encode(indices, values):
    ids, vals = array('I', indices), array('d', values)
    if sys.byteorder != 'little':
        ids.byteswap(); vals.byteswap()
    return zlib.compress(ids.tobytes() + vals.tobytes(), 6)


def decode(payload, nnz, cell_count):
    if not 0 <= nnz <= cell_count:
        raise ValueError('Invalid expression block length')
    try:
        decoder = zlib.decompressobj()
        raw = decoder.decompress(payload, nnz * 12 + 1)
        if len(raw) != nnz * 12 or not decoder.eof or decoder.unused_data:
            raise ValueError('Invalid expression block size')
    except zlib.error as exc:
        raise ValueError('Corrupt expression block') from exc
    ids, vals = array('I'), array('d')
    ids.frombytes(raw[:nnz * 4]); vals.frombytes(raw[nnz * 4:])
    if sys.byteorder != 'little':
        ids.byteswap(); vals.byteswap()
    return ids, vals


def insert_gene(db, name, indices, values):
    count = db.execute('SELECT count(*) FROM expression_cell').fetchone()[0]
    if len(indices) != len(values) or any(not 0 <= i < count for i in indices):
        raise ValueError('Invalid cell indices')
    if any(a >= b for a, b in zip(indices, indices[1:])):
        raise ValueError('Cell indices must be strictly increasing')
    if any(not math.isfinite(v) or v <= 0 for v in values):
        raise ValueError('Stored expression values must be positive and finite')
    db.execute('INSERT INTO expression_gene VALUES (?,?,?)', (name, len(indices), encode(indices, values)))


def query_gene(path, gene, cells):
    with closing(sqlite3.connect(Path(path).resolve().as_uri() + '?mode=ro', uri=True)) as db:
        row = db.execute('SELECT nnz,payload FROM expression_gene WHERE name=?', (gene,)).fetchone()
        if row is None:
            raise KeyError(gene)
        count = db.execute('SELECT count(*) FROM expression_cell').fetchone()[0]
        indices, values = decode(row[1], row[0], count)
        requested = list(dict.fromkeys(cells))
        ordinals = {}
        for start in range(0, len(requested), 500):
            chunk = requested[start:start + 500]
            ordinals.update(db.execute('SELECT cell_id,ordinal FROM expression_cell WHERE cell_id IN ('
                                      + ','.join('?' for _ in chunk) + ')', chunk))
        if len(ordinals) != len(requested):
            raise ValueError('Unknown cell ID')
        from bisect import bisect_left
        result = []
        for cell in requested:
            ordinal = ordinals[cell]
            pos = bisect_left(indices, ordinal)
            value = values[pos] if pos < len(indices) and indices[pos] == ordinal else 0.0
            result.append((cell, value))
        return result


def validate_store(path):
    with closing(sqlite3.connect(Path(path).resolve().as_uri() + '?mode=ro', uri=True)) as db:
        cells = db.execute('SELECT count(*) FROM expression_cell').fetchone()[0]
        genes = nonzero = 0
        for nnz, payload in db.execute('SELECT nnz,payload FROM expression_gene'):
            indices, values = decode(payload, nnz, cells)
            if any(i >= cells for i in indices) or any(a >= b for a,b in zip(indices, indices[1:])):
                raise ValueError('Invalid expression cell indices')
            if any(not math.isfinite(v) or v <= 0 for v in values):
                raise ValueError('Invalid expression values')
            genes += 1; nonzero += nnz
        return {'cells': cells, 'genes': genes, 'nonzero': nonzero}
