"""Verify the data digests, then run every check. Usage: python run_all.py

Exit status 0 means every digest matched and every check passed. The full run takes one to two minutes; the
receiver check uses exact integer arithmetic over 81576 rows and is the slowest part.
"""
import hashlib
import runpy
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def digests():
    bad = 0
    lines = (ROOT / 'SHA256SUMS').read_text(encoding='utf-8').split('\n')
    for line in filter(None, lines):
        want, name = line.split('  ', 1)
        got = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if got != want:
            print(f'  DIGEST MISMATCH {name}')
            bad += 1
    print(f'  {len(list(filter(None, lines))) - bad} data files match SHA256SUMS')
    return bad == 0


def main():
    print('== data digests')
    if not digests():
        sys.exit(1)
    for name in ('check_receiver', 'check_pickup', 'check_tables'):
        print(f'== {name}')
        t = time.time()
        runpy.run_path(str(ROOT / 'checks' / f'{name}.py'), run_name='__main__')
        print(f'   ({time.time() - t:.1f} s)')
    print('== all checks passed')


if __name__ == '__main__':
    main()
