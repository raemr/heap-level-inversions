"""Run the registered research checks; propagate every failure."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    manifest = json.loads((ROOT/'verification.json').read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--track', choices=[*manifest['tracks'], 'all'], default='all')
    parser.add_argument('--verify', action='store_true', help='compatibility flag')
    args = parser.parse_args()
    selected = manifest['default'] if args.track == 'all' else [args.track]
    rows = []
    logdir = ROOT/'.verify-logs'
    logdir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='heap-verify-') as tmp:
        for track in selected:
            for index, command in enumerate(manifest['tracks'][track]):
                cmd = [part.replace('{tmp}', tmp) for part in command]
                if cmd[0] == 'python3':
                    cmd[0] = sys.executable
                log = logdir/f'{track}-{index}.log'
                print(f'Running {track}: {command}', file=sys.stderr, flush=True)
                with log.open('w') as output:
                    result = subprocess.run(cmd, cwd=ROOT, stdout=output,
                                            stderr=subprocess.STDOUT)
                rows.append({'track': track, 'command': command,
                             'returncode': result.returncode,
                             'log': str(log.relative_to(ROOT))})
                if result.returncode:
                    print(log.read_text()[-8000:], file=sys.stderr)
    print(json.dumps({'checks': rows}, indent=2))
    return int(any(row['returncode'] for row in rows))


if __name__ == '__main__':
    sys.exit(main())
