"""Reject empty or malformed generated result files."""
import json
from pathlib import Path


def reject_nonfinite(value):
    raise ValueError(f'Non-finite JSON number: {value}')


def validate(root=None):
    root = Path(__file__).parent if root is None else Path(root)
    checked = []
    paths = [p for track in ('inversions', 'repair', 'xy')
             for p in (root/track/'results').glob('*')]
    for path in sorted(paths):
        if path.suffix not in ('.json', '.jsonl'):
            continue
        content = path.read_text()
        if not content.strip():
            raise ValueError(f'{path}: empty result file')
        if path.suffix == '.json':
            json.loads(content, parse_constant=reject_nonfinite)
        else:
            for line_number, line in enumerate(content.splitlines(), 1):
                if not line.strip():
                    raise ValueError(f'{path}:{line_number}: blank JSONL record')
                json.loads(line, parse_constant=reject_nonfinite)
        checked.append(str(path.relative_to(root)))
    if not checked:
        raise ValueError('No result files found')
    return checked


if __name__ == '__main__':
    print(json.dumps({'valid_result_files': validate()}, indent=2))
