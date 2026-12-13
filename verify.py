"""Audit the ring-and-loop certificate; optionally run the interval checker."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(pairs) == len(result), 'duplicate JSON key')
    return result


def rational(value):
    require(isinstance(value, str) and len(value) <= 80 and
            re.fullmatch(r'-?[0-9]+(?:\.[0-9]+|/[1-9][0-9]*)?', value),
            f'invalid rational: {value!r}')
    return Fraction(value)


def integer(value, low, high):
    require(type(value) is int and low <= value <= high, f'invalid integer: {value!r}')


def det(left, right):
    return left[0]*right[1] - left[1]*right[0]


def geometry(item, energy):
    require(set(item) == {'name', 'center', 'u', 's', 'segments'}, 'h-set schema')
    integer(item['segments'], 1, 256)
    vectors = []
    for key in ('center', 'u', 's'):
        pair = item[key]
        require(type(pair) is list and len(pair) == 2, 'expected coordinate pair')
        vectors.append(tuple(map(rational, pair)))
    center, along, across = vectors
    require(det(along, across) != 0, 'singular box')
    reach = [abs(first)+abs(second) for first, second in zip(along, across)]
    low = center[0]-reach[0]
    high = center[0]+reach[0]
    momentum = abs(center[1])+reach[1]
    require(high < 1 and 2*energy-max(low**2, high**2)-momentum**2+2*low**3/3 > 0,
            'section inclusion not established')
    return center, along, across


def separate(left, right):
    delta = tuple(first-second for first, second in zip(left[0], right[0]))
    spans = left[1:]+right[1:]
    return any(abs(det(axis, delta)) > sum(abs(det(axis, vec)) for vec in spans)
               for axis in spans)


def entropy(size):
    scale = 10**15
    low, high = scale, 2*scale
    while high-low > 1:
        mid = (low+high)//2
        if (mid-scale)*mid**(size-1) < scale**size:
            low = mid
        else:
            high = mid
    ratio = Fraction(low-scale, low+scale)
    bound = 2*sum(ratio**power/power for power in range(1, 12, 2))
    print(f'rho > {low}/{scale}; log(rho) > {int(bound*scale)}/{scale}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checker', type=Path)
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent/'submission'
    raw = (folder/'certificate.json').read_bytes()
    require(len(raw) <= 4*1024**2, 'oversized file')
    print('SHA-256:', hashlib.sha256(raw).hexdigest())
    doc = json.loads(raw, object_pairs_hook=unique)
    require(set(doc) == {'E', 'integrator', 'hsets', 'coverings'}, 'document schema')
    energy = rational(doc['E'])
    require(0 < energy < Fraction(1, 6), 'expected subcritical energy')
    settings = doc['integrator']
    require(set(settings) == {'bits', 'order', 'tm_degree', 'step'}, 'integrator schema')
    integer(settings['bits'], 64, 192)
    integer(settings['order'], 8, 28)
    integer(settings['tm_degree'], 1, 5)
    require(Fraction(1, 64) <= rational(settings['step']) <= Fraction(1, 2), 'step')
    items = doc['hsets']
    size = len(items)
    require(type(items) is list and 2 <= size <= 200, 'expected 2 to 200 boxes')
    names = [str(idx) for idx in range(size)]
    require([item['name'] for item in items] == names, 'expected consecutive names')
    boxes = [geometry(item, energy) for item in items]
    for first, second in combinations(range(size), 2):
        require(separate(boxes[first], boxes[second]), f'overlap: {first}, {second}')
    edges = doc['coverings']
    ring = set(zip(names, names[1:]+names[:1]))
    require(type(edges) is list and len(edges) == size+1 and
            all(type(edge) is list and len(edge) == 2 for edge in edges) and
            set(map(tuple, edges)) == ring | {('0','0')}, 'expected ring plus loop')
    print(f'E = {energy}; {size} disjoint boxes; {len(edges)} claimed edges')
    entropy(size)
    if not args.checker:
        print('Static checks only. Use --checker to verify coverings.')
        return
    sys.stdout.flush()
    result = subprocess.run([sys.executable, '-B', str(args.checker.resolve()), str(folder)],
                            env=dict(os.environ, RSI_CHECK_WORKERS='4'), text=True,
                            stdout=subprocess.PIPE)
    print(result.stdout, end='')
    result.check_returncode()
    verdict = json.loads(result.stdout.splitlines()[-1])
    require(verdict['valid'] is True and rational(verdict['certified_E']) == energy, 'checker failed')


if __name__ == '__main__':
    main()
