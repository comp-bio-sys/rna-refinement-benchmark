#!/usr/bin/env python3
"""Independent local implementation of a historical RNA-Puzzles/MolProbity workflow.

The RNAQUA server implementation was unavailable for inspection or execution.
The canonical heavy-atom payload is processed through the 2012-vintage Duke
Reduce and Probe programs. See results/rnaqua4/README.md for scope and sources.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / 'tools/rnaqua4'
REDUCE = TOOLS / 'reduce2012/reduce_src/reduce'
PROBE = TOOLS / 'probe2012/probe'
OUT = ROOT / 'results/rnaqua4'
BASE = ROOT / 'tools/rnmore/lib/rnaqua/src/test/resources/edu/put/ma'
SINGLE = BASE / 'SINGLE-STRUCTURE-ANALYSIS/SCORES/CLASH-SCORE'
CONTEXT = BASE / 'ANALYSIS-WITHIN-CONTEXT-OF-REFERENCE-STRUCTURE/SCORES/ALL-SCORES-AT-ONCE'
FIXTURES = (SINGLE / 'continuous-models/4_adamiak_1_rpr.pdb',
            SINGLE / 'incontinuous-models/14_ChenPostExp_1_rpr.pdb',
            CONTEXT / 'continuous-models/models/8_Bujnicki_1_rpr.pdb')
ALIGN = 'U_1,31|U_33,29'
BUILD = ('-quiet', '-build', '-norotmet', '-allalt', '-')
ONES = ('-u', '-q', '-mc', '-het', '-once', 'alta ogt33 not water', 'alta ogt33', '-')
COUNT = ('-c', '-q', '-mc', '-het', '-once', 'alta ogt33 not water', 'none', '-')


def sha(b):
    return hashlib.sha256(b).hexdigest()


def run(binary, options, payload):
    p = subprocess.run([str(binary), *options], input=payload, capture_output=True,
                       timeout=160, env=dict(os.environ, REDUCE_HET_DICT=os.devnull, LC_ALL='C'))
    if p.returncode:
        raise RuntimeError(f'{binary.name} {options[0]} returned {p.returncode}, {p.stderr[-400:]!r}')
    return p.stdout, p.stderr


def normalize(data, fragments=None):
    wanted = set()
    if fragments:
        for token in fragments.split('|'):
            match = re.fullmatch(r'([a-zA-Z0-9])_(-?\d+),(\d+)', token)
            if not match:
                raise ValueError('unsupported selection: ' + token)
            chain, start, length = match.groups()
            segment = {(chain, i) for i in range(int(start), int(start)+int(length))}
            if not segment or segment & wanted:
                raise ValueError('missing or overlapping fragments')
            wanted.update(segment)
    found = set()
    atoms, seen, nocc = [], set(), 0
    for line in data.decode('ascii').splitlines():
        if line.startswith('HETATM'):
            raise ValueError('unsupported HETATM')
        if not line.startswith('ATOM  '):
            continue
        residue = (line[21], int(line[22:26]))
        if wanted and residue not in wanted:
            continue
        found.add(residue)
        if line[16] != ' ' or line[17:20].strip() not in ('A', 'C', 'G', 'U'):
            raise ValueError('canonical single-conformer RNA only')
        if line[12:16].strip().startswith(('H', 'D')) or line[76:78].strip() in ('H', 'D'):
            raise ValueError('heavy-atom-only PDB input required')
        key = line[12:27]
        if key in seen or not all(math.isfinite(float(line[i:i+8])) for i in (30, 38, 46)):
            raise ValueError('duplicate atom or nonfinite coordinate')
        seen.add(key)
        nocc += float(line[54:60].strip() or 0) != 1
        atoms.append(line[:54] + '  1.00' + line[60:66].ljust(6) + '          ' + line[76:78].rjust(2))
    if not atoms or wanted - found:
        raise ValueError('no RNA atoms or missing selected residues')
    return ('\n'.join(atoms)+'\nEND\n').encode(), len(atoms), nocc


def parse_contacts(data):
    contacts, hydrogen_bonds = {}, set()
    for line in data.decode('ascii').splitlines():
        x = line.split(':')
        if len(x) < 7 or x[2] not in ('so', 'bo', 'hb', 'wc', 'cc'):
            raise ValueError('unexpected Probe row ' + line[:120])
        if x[2] in ('wc', 'cc'):
            continue
        key = tuple(sorted(x[3:5]))
        gap = float(x[6])
        if x[2] == 'hb':
            hydrogen_bonds.add(key)
        elif gap <= -.4 and gap < contacts.get(key, 0):
            contacts[key] = gap
    return [[*key, contacts[key]] for key in sorted(contacts.keys() - hydrogen_bonds)], len(contacts.keys() & hydrogen_bonds)


def score(path, fragments=None):
    raw = Path(path).read_bytes()
    data, heavy, nocc = normalize(raw, fragments)
    built, err = run(REDUCE, BUILD, data)
    n_after = sum(s.startswith(b'ATOM  ') for s in built.splitlines())
    counts, _ = run(PROBE, COUNT, built)
    count, = re.findall(rb'(?m)^atoms selected:[ \t]*(\d+)', counts)
    n_atoms = int(count)
    if not n_atoms == n_after > heavy:
        raise ValueError(f'atom count mismatch: {heavy} input, {n_after} built, {n_atoms} selected')
    dots, _ = run(PROBE, ONES, built)
    pairs, exclusions = parse_contacts(dots)
    clashes = len(pairs)
    full = 1000 * clashes / n_atoms
    return dict(score=round(full, 2), unrounded=full, n_atoms=n_atoms, n_clashes=clashes, fragments=fragments,
                n_heavy=heavy, n_occupancy_reset=nocc, n_skipped_h=err.count(b'SKIPPED H('),
                n_excluded_hbond=exclusions, input_sha256=sha(raw), normalized_sha256=sha(data),
                built_sha256=sha(built), dots_sha256=sha(dots), contacts=pairs)


if __name__ == '__main__':
    for p in (map(Path,sys.argv[1:]) if sys.argv[1:] else FIXTURES):
        output = score(p, ALIGN if not sys.argv[1:] and p == FIXTURES[1] else None)
        print(p.name, json.dumps({k:v for k,v in output.items() if k != 'contacts'}))
