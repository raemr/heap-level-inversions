"""Mechanical checks only: registry coverage, instructions and manuscript inventory."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
required = ['AGENTS.md', 'RESEARCH.md', 'README.md',
            'docs/chatgpt-project-instructions.md', '.github/pull_request_template.md']
for track in ('inversions', 'repair', 'xy'):
    required += [track+'/README.md', track+'/AGENTS.md']
for name in required:
    assert (ROOT/name).is_file(), f'Missing {name}'
    assert (ROOT/name).read_text().strip(), f'Empty {name}'
# AGENTS.md is the only agent instruction file; a CLAUDE.md would be a second policy.
stray = sorted(str(p.relative_to(ROOT)) for p in ROOT.rglob('CLAUDE.md')
               if '.git' not in p.parts and '.claude' not in p.parts)
assert not stray, f'Use AGENTS.md, not CLAUDE.md: {stray}'
manifest = json.loads((ROOT/'verification.json').read_text())
registered = {key for key in manifest['script_inventory']}
actual = {str(p.relative_to(ROOT)) for track in ('inversions', 'repair', 'xy')
          for p in (ROOT/track).glob('*.py') if p.name != '__init__.py'}
assert registered == actual, {'unregistered': sorted(actual-registered),
                              'missing': sorted(registered-actual)}
for path, entry in manifest['script_inventory'].items():
    assert entry['kind'] in ('routine', 'optional', 'runner'), path
    assert entry['command'] and entry['reason'], path
    if entry['kind'] == 'routine':
        assert entry['command'] in manifest['tracks'][path.split('/')[0]], path
papers = {str(p.relative_to(ROOT)) for track in ('inversions', 'repair')
          for p in (ROOT/track/'paper').glob('*.tex')}
assert papers == set(manifest['manuscripts']), 'Register every manuscript build'
for source, build in manifest['manuscripts'].items():
    assert build in manifest['tracks']['papers'], source
    assert (ROOT/Path(source).with_suffix('.pdf')).is_file(), source
assert set(manifest['default']) == {'protocol','inversions','repair','xy','review','artifacts'}
print(json.dumps({'required_files': len(required), 'registered_scripts': len(actual),
                  'manuscripts': sorted(papers), 'scope': 'structure, not mathematical correctness'}))
