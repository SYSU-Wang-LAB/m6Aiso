"""Extract DRACH features from Nanopolish eventalign (5-mer, --signal-index).
Rows for a given (contig, read) must be contiguous. Transcript order is free.
Only one read's signals are held in memory. A temporary SQLite index on disk
detects split reads so an incomplete result cannot silently replace the output.
"""
import argparse
import gzip
import math
import os
import re
import sqlite3
import sys
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

DRACH = re.compile('[AGT][AG]AC[ACT]')
HEADER = ('kmer','kmer_contig_readindex_tranpos','P1_mean','P1_std','P1_length',
          'P0_mean','P0_std','P0_length','N1_mean','N1_std','N1_length','baseflank')


def events(src, stats):
    cols = src.readline().rstrip('\r\n').split('\t')
    read_col = 'read_name' if 'read_name' in cols else 'read_index'
    names = ['contig', read_col, 'position', 'reference_kmer', 'model_kmer',
             'event_level_mean','event_stdv','event_length','start_idx','end_idx']
    missing = set(names).difference(cols)
    if missing:
        raise ValueError('Missing eventalign columns: ' + ', '.join(sorted(missing)))
    indices = [cols.index(k) for k in names]
    for n, line in enumerate(src, 2):
        fields = line.rstrip('\r\n').split('\t')
        if len(fields) != len(cols):
            stats['malformed'] += 1
            continue
        contig, read, pos, ref, model, mean, std, dwell, start, end = (
            fields[i] for i in indices)
        if len(ref) != 5:
            raise ValueError(f'Line {n}: expected a 5-mer, got {ref!r}')
        if ref != model:
            stats['mismatch'] += 1
            continue
        try:
            weight = int(end) - int(start)
            values = float(mean), float(std), float(dwell)
            center = int(pos) + 2
            if weight <= 0 or not all(map(math.isfinite, values)):
                raise ValueError
        except ValueError:
            stats['malformed'] += 1
            continue
        yield (contig, read), center, ref, weight, values


def extract(key, rows, output):
    contig, read = key
    transcript = contig.split('.')[0]
    data = {}
    for _, pos, ref, weight, (mean, std, dwell) in rows:
        if pos not in data:
            data[pos] = [ref, 0, 0., 0., 0.]
        row = data[pos]
        if row[0] != ref:
            raise ValueError(f'Conflicting reference k-mers at {key}, position {pos}')
        row[1] += weight
        row[2] += weight * mean
        row[3] += weight * std
        row[4] += weight * dwell

    count = 0
    for pos, center in data.items():
        motif = center[0]
        if not DRACH.fullmatch(motif) or pos-1 not in data or pos+1 not in data:
            continue
        left, right = data[pos-1], data[pos+1]
        features = [motif, f'{motif}_{transcript}_{read}_{pos}']
        # Preserve legacy P1, P0, N1 order and weighted event_length.
        for _, w, mean, std, dwell in (right, center, left):
            features.extend((str(round(mean/w, 1)), str(std/w), str(dwell/w)))
        features.append(left[0][0] + motif + right[0][-1])
        output.write('\t'.join(features) + '\n')
        count += 1
    return count


def splitnanopolish_candidatecurrent(nanopolishfile, number, outpath, force=False):
    number = int(number)
    if number < 1:
        raise ValueError('--number must be a positive integer')
    folder = Path(outpath)
    folder.mkdir(parents=True, exist_ok=True)
    dest = folder / 'Candidatecurrent.tsv'
    if dest.exists() and not force:
        raise FileExistsError(f'{dest} exists. Use another directory or --force.')
    if dest.resolve() == Path(nanopolishfile).resolve():
        raise ValueError('Input and output cannot be the same file')
    stats = dict(mismatch=0, malformed=0)
    reads = candidates = batches = 0
    batch = set()
    with open(nanopolishfile, 'rb') as check:
        opener = gzip.open if check.read(2) == b'\x1f\x8b' else open
    with TemporaryDirectory(dir=str(folder)) as tmp:
        staged = Path(tmp) / dest.name
        db = sqlite3.connect(str(Path(tmp) / 'reads.db'))
        try:
            db.execute('CREATE TABLE seen(c TEXT,r TEXT,PRIMARY KEY(c,r)) WITHOUT ROWID')
            with opener(nanopolishfile, 'rt') as src, staged.open('w') as out:
                out.write('\t'.join(HEADER) + '\n')
                for key, rows in groupby(events(src, stats), key=lambda event: event[0]):
                    contig, read = key
                    if contig not in batch and len(batch) >= number:
                        batches += 1
                        out.flush()
                        batch.clear()
                    batch.add(contig)
                    try:
                        db.execute('INSERT INTO seen VALUES (?,?)', key)
                    except sqlite3.IntegrityError:
                        raise ValueError(f'Split read {key}: group input by contig and read first') from None
                    candidates += extract(key, rows, out)
                    reads += 1
                    if reads % 100000 == 0:
                        db.commit()
                        print(f'reads={reads} candidates={candidates}', file=sys.stderr, flush=True)
                batches += bool(batch)
        finally:
            db.close()
        if not reads and stats['malformed']:
            raise ValueError('No usable reads. Check eventalign fields and signal indices.')
        if force:
            os.replace(staged, dest)
        else:
            os.link(staged, dest)
    print(f'batches={batches} reads={reads} candidates={candidates} '
          f'mismatch={stats["mismatch"]} malformed={stats["malformed"]}', file=sys.stderr)


def args_make(parser):
    parser.add_argument('-i','--nanopolish_result','--input_nanopolish', required=True)
    parser.add_argument('-n','--number', type=int, default=100,
                        help='Distinct contigs per output flush batch (default 100)')
    parser.add_argument('-o','--out_dir', required=True)
    parser.add_argument('--force', action='store_true', help='Replace existing output on success')
    return parser


def main(args):
    source = getattr(args, 'nanopolish_result', None) or args.input_nanopolish
    splitnanopolish_candidatecurrent(source, args.number, args.out_dir, getattr(args, 'force', False))


if __name__ == '__main__':
    parser = args_make(argparse.ArgumentParser(description=__doc__))
    try:
        main(parser.parse_args())
    except (ValueError, OSError, sqlite3.Error) as error:
        parser.error(str(error))
