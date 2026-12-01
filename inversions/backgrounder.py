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
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / 'inversions/site/index.html'
PAPER = ROOT / 'inversions/paper/heap-inversions'
# Constants quoted in the page text; each must still appear in the paper source.
CONSTANTS = ['0.0275451', '0.1947288', '0.2030499', '0.0033489']
REF = re.compile(r'<span data-ref="([^"]+)">[^<]*</span>')
META = re.compile(r'<span data-paper="(date|pages)">[^<]*</span>')
PAGES_MARK = '<!-- paper-pages -->'


def source_checks(html, tex):
    labels = set(re.findall(r'\\label\{([^}]+)\}', tex))
    refs = set(REF.findall(html))
    errors = [f'page cites missing label {r}' for r in sorted(refs - labels)]
    errors += [f'constant {c} no longer in the paper' for c in CONSTANTS if c not in tex]
    if html.count(PAGES_MARK) != 1:
        errors.append('page needs exactly one paper-pages marker')
    if not re.search(r'\\date\{[^}]+\}', tex):
        errors.append('paper has no \\date')
    return {'refs': len(refs), 'labels': len(labels)}, errors


def aux_numbers(aux):
    return {k: v for k, v in re.findall(r'\\newlabel\{([^}@]+)\}\{\{([^}]*)\}', aux)}


def paper_date(tex):
    raw = re.search(r'\\date\{([^}]+)\}', tex).group(1).strip()
    d = datetime.datetime.strptime(raw, '%B %d, %Y')
    return f'{d.day} {d:%B %Y}'


def build(out):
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
    if out.exists():
        shutil.rmtree(out)
    (out / 'paper').mkdir(parents=True)
    (out / 'index.html').write_text(html)
    (out / '.nojekyll').write_text('')
    (out / 'README.md').write_text(
        'Generated from inversions/site and inversions/paper in the heap-level-inversions\n'
        'repository by `python3 -m inversions.backgrounder`. Do not edit here.\n')
    shutil.copy(pdf, out / 'paper/heap-inversions.pdf')
    subprocess.run(['pdftoppm', '-r', '150', '-png', str(pdf), str(out / 'paper/p')], check=True)
    for f in (out / 'paper').glob('p-*.png'):  # pdftoppm pads to the page-count width
        f.rename(f.with_name(f'p{int(f.stem[2:]):02d}.png'))
    return {'out': str(out), 'pages': pages, 'date': meta['date'], 'refs': len(set(REF.findall(html)))}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true', help='check the page source against the paper source')
    ap.add_argument('--out', type=Path, help='build the site into this directory')
    a = ap.parse_args()
    if a.verify or not a.out:
        stats, errors = source_checks(SITE.read_text(), PAPER.with_suffix('.tex').read_text())
        print(json.dumps({'check': 'backgrounder-source', **stats, 'errors': errors}))
        if errors:
            sys.exit(1)
    if a.out:
        print(json.dumps(build(a.out)))


if __name__ == '__main__':
    main()
