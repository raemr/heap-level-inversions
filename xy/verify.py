"""Run the X+Y track's documented verification commands from the repo root."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def verify():
    checked = []
    for path in sorted(Path(__file__).parent.glob('*.py')):
        if path.stem in ('__init__', 'verify', 'benchmark_xy'):
            continue
        module = 'xy.' + path.stem
        result = subprocess.run([sys.executable, '-m', module, '--verify'],
                                capture_output=True, text=True,
                                cwd=Path(__file__).resolve().parent.parent)
        if result.returncode:
            sys.stderr.write(result.stderr + result.stdout)
            raise RuntimeError('Verification failed: ' + module)
        json.loads(result.stdout)
        checked.append(module)
        print('Passed: ' + module, file=sys.stderr, flush=True)
    return checked


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps({'passed_modules': verify()}, indent=2))
