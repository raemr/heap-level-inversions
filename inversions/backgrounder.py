"""Build the public backgrounder page from inversions/site and the paper.

The page source cites the paper through <span data-ref="label">, filled from
the LaTeX .aux file at build time, so renumbering the paper updates the page.

  python3 -m inversions.backgrounder --verify       # source checks, no TeX
  python3 -m inversions.backgrounder --out _site    # needs a built .aux, pdfinfo, pdftoppm
"""
import argparse
import datetime
import json
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_HALF_EVEN, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / 'inversions/site/index.html'
PAPER = ROOT / 'inversions/paper/heap-inversions'
getcontext().prec = 40
# Authoritative values for every <span data-const="name"> on the page, from the
# certified enclosures (inversions/notes/parameter-status.md, variance-certificate.md,
# mean-constant-conjecture.md; C and gamma are numerical, not certified).
# Each displayed value must equal the authoritative value rounded to its digits.
_V = Decimal('0.003348930699892714')
CONSTANTS = {
    'c': Decimal('0.027545071034416883'),
    'beta': Decimal('0.19472883045856718'),
    'kappa': Decimal('0.20304990368874287'),
    'v': _V,
    'sd': _V.sqrt(),
    'pct': 300*Decimal('0.027545071034416883'),  # share of cross-level pairs, 3c, in percent
    'C': Decimal('0.14443069650012810561'),     # magnitude; the page prints the minus sign
    'gamma': Decimal('0.022258714924047664930'),
}
# Constants the paper quotes to 7 decimal places; the paper must still agree.
PAPER_CONSTANTS = ('c', 'beta', 'kappa', 'v')
# Script constants in the page; must agree with CONSTANTS to the digits shown.
SCRIPT_CONSTANTS = {'c': r'"c":([0-9.e-]+)', 'beta': r'"beta":([0-9.e-]+)',
                    'kappa': r'"kappa":([0-9.e-]+)', 'v': r'\bV = ([0-9.]+)'}
CONST = re.compile(r'<span data-const="([^"]+)">([^<]*)</span>')
OUTPUT_MARK = '.backgrounder-output'
REF = re.compile(r'<span data-ref="([^"]+)">[^<]*</span>')
META = re.compile(r'<span data-paper="(date|pages)">[^<]*</span>')
PAGES_MARK = '<!-- paper-pages -->'


def source_checks(html, tex):
    labels = set(re.findall(r'\\label\{([^}]+)\}', tex))
    refs = set(REF.findall(html))
    errors = [f'page cites missing label {r}' for r in sorted(refs - labels)]
    errors += constant_errors(html, tex)
    if html.count(PAGES_MARK) != 1:
        errors.append('page needs exactly one paper-pages marker')
    if not re.search(r'\\date\{[^}]+\}', tex):
        errors.append('paper has no \\date')
    return {'refs': len(refs), 'labels': len(labels)}, errors


def rounded(value, shown):
    """value rounded to the number of decimals in the string shown."""
    places = len(shown.split('.')[1]) if '.' in shown else 0
    return value.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_EVEN)


def constant_errors(html, tex):
    errors, seen = [], set()
    for name, shown in CONST.findall(html):
        if name not in CONSTANTS:
            errors.append(f'unknown constant {name}')
            continue
        seen.add(name)
        try:
            ok = Decimal(shown) == rounded(CONSTANTS[name], shown)
        except ArithmeticError:
            ok = False
        if not ok:
            errors.append(f'page shows {name}={shown}, expected {rounded(CONSTANTS[name], shown)}')
    errors += [f'page never shows {n}' for n in PAPER_CONSTANTS if n not in seen]
    for name in PAPER_CONSTANTS:
        v = CONSTANTS[name]
        seven = str(v.quantize(Decimal('1e-7'), rounding=ROUND_HALF_EVEN))
        if seven not in tex:
            errors.append(f'paper no longer quotes {name}={seven}')
    script = html[html.find('<script>'):]
    for name, pat in SCRIPT_CONSTANTS.items():
        m = re.search(pat, script)
        if not m:
            errors.append(f'script constant {name} not found')
        elif Decimal(m.group(1)) != rounded(CONSTANTS[name], m.group(1)) and \
                abs(Decimal(m.group(1))-CONSTANTS[name]) > Decimal('1e-16'):
            errors.append(f'script {name}={m.group(1)} disagrees with {CONSTANTS[name]}')
    return errors


def safe_output(out):
    """Resolve out and refuse anything that overlaps the sources or the repo root."""
    out = out.resolve()
    inputs = [SITE, PAPER.with_suffix('.tex'), PAPER.with_suffix('.pdf'), PAPER.with_suffix('.aux'),
              Path(__file__).resolve()]
    if out == ROOT or out in ROOT.parents or any(out == p or out in p.parents for p in inputs):
        sys.exit(f'refusing --out {out}: it contains or is a build input or the repository root')
    if any(p == out or p in out.parents for p in (SITE.parent, PAPER.parent)):
        sys.exit(f'refusing --out {out}: inside a source directory')
    if out.exists() and (not out.is_dir() or (any(out.iterdir()) and not (out / OUTPUT_MARK).exists())):
        sys.exit(f'refusing --out {out}: exists and was not created by this builder')
    return out


def aux_numbers(aux):
    return {k: v for k, v in re.findall(r'\\newlabel\{([^}@]+)\}\{\{([^}]*)\}', aux)}


def paper_date(tex):
    raw = re.search(r'\\date\{([^}]+)\}', tex).group(1).strip()
    d = datetime.datetime.strptime(raw, '%B %d, %Y')
    return f'{d.day} {d:%B %Y}'


def build(out):
    out = safe_output(out)
    html, tex = SITE.read_text(), PAPER.with_suffix('.tex').read_text()
    _, errors = source_checks(html, tex)
    nums = aux_numbers(PAPER.with_suffix('.aux').read_text())
    errors += [f'label {r} not in .aux; build the paper first'
               for r in sorted(set(REF.findall(html)) - nums.keys())]
    if errors:
        sys.exit('\n'.join(errors))
    pdf = PAPER.with_suffix('.pdf')
    info = subprocess.run(['pdfinfo', str(pdf)], capture_output=True, text=True, check=True).stdout
    pages = int(re.search(r'^Pages:\s+(\d+)', info, re.M).group(1))
    meta = {'date': paper_date(tex), 'pages': str(pages)}
    html = REF.sub(lambda m: f'<span data-ref="{m.group(1)}">{nums[m.group(1)]}</span>', html)
    html = META.sub(lambda m: f'<span data-paper="{m.group(1)}">{meta[m.group(1)]}</span>', html)
    imgs = '\n'.join(f'      <img src="paper/p{i:02d}.png" alt="Page {i} of {pages} of the paper" '
                     f'width="1275" height="1650" loading="lazy">' for i in range(1, pages + 1))
    html = html.replace(PAGES_MARK, imgs)
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix='.backgrounder-', dir=out.parent))
    try:
        write_site(stage, html, pdf)
        if out.exists():
            shutil.rmtree(out)  # safe_output checked it is our own marked output
        stage.rename(out)
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    return {'out': str(out), 'pages': pages, 'date': meta['date'], 'refs': len(set(REF.findall(html)))}


def write_site(out, html, pdf):
    (out / 'paper').mkdir()
    (out / OUTPUT_MARK).write_text('Generated by python3 -m inversions.backgrounder; safe to replace.\n')
    (out / 'index.html').write_text(html)
    (out / '.nojekyll').write_text('')
    (out / 'README.md').write_text(
        'Generated from inversions/site and inversions/paper in the heap-level-inversions\n'
        'repository by `python3 -m inversions.backgrounder`. Do not edit here.\n')
    shutil.copy(pdf, out / 'paper/heap-inversions.pdf')
    subprocess.run(['pdftoppm', '-r', '150', '-png', str(pdf), str(out / 'paper/p')], check=True)
    for f in (out / 'paper').glob('p-*.png'):  # pdftoppm pads to the page-count width
        f.rename(f.with_name(f'p{int(f.stem[2:]):02d}.png'))


def self_tests(html, tex):
    """Negative tests from the 2026-11-30 audit (findings F0, F4)."""
    wrong_page = html.replace('0.0275451', '9.9999999')
    assert any('expected' in e for e in constant_errors(wrong_page, tex)), 'wrong HTML constant accepted'
    wrong_script = re.sub(r'\bV = 0\.0033489', 'V = 0.0034', html)
    assert any(e.startswith('script v') for e in constant_errors(wrong_script, tex)), 'wrong script V accepted'
    unmarked = html.replace('data-const="beta"', 'data-const="betta"')
    assert constant_errors(unmarked, tex), 'unknown constant name accepted'
    refused = 0
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / 'keep.txt').write_text('not ours')
        for bad in (ROOT, ROOT / 'inversions', SITE.parent, PAPER.parent, ROOT.parent, Path(tmp)):
            try:
                safe_output(bad)
            except SystemExit:
                refused += 1
        assert refused == 6, f'unsafe --out accepted ({refused}/6 refused)'
        safe_output(Path(tmp) / 'fresh')  # a new directory is fine
    return {'negative_tests': 3, 'unsafe_outputs_refused': refused}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true', help='check the page source against the paper source')
    ap.add_argument('--out', type=Path, help='build the site into this directory')
    a = ap.parse_args()
    if a.verify or not a.out:
        html, tex = SITE.read_text(), PAPER.with_suffix('.tex').read_text()
        stats, errors = source_checks(html, tex)
        stats.update(self_tests(html, tex))
        print(json.dumps({'check': 'backgrounder-source', **stats, 'errors': errors}))
        if errors:
            sys.exit(1)
    if a.out:
        print(json.dumps(build(a.out)))


if __name__ == '__main__':
    main()
