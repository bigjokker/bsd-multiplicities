"""Run all exact finite checks and compare new outputs to the archived results."""
import csv
import json
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from rank3 import check
from verify import COEFS, NORMS, WITNESSES, factors
from fractions import Fraction
from math import isqrt, prod
from residues import family, graph


def early_tables(source):
    """Connect the printed tables to the inputs recomputed by verify.py."""
    def section(name):
        return source.split(r'\topic{' + name + ' ', 1)[1].split(r'\topic{', 1)[0]

    def compact(s):
        return ''.join(s.replace('$', '').split())

    family, two = map(compact, (section('7'), section('8')))
    for tag, coefficients in zip(['A_i','B_i'],zip(*COEFS),strict=True):
        assert tag + '&' + '&'.join(map(str,coefficients)) in family
    saved = (ROOT/'expected.txt').read_text().splitlines()[:4]
    blocks = ('1|2|3|4|5|6','135|246','123456','1256|34')
    for line, partition in zip(saved, blocks, strict=True):
        result = json.loads(line)
        t = result['t']
        D = (-1 if t<0 else 1) * prod(p for p,e in factors(7*t).items() if e % 2)
        sizes = '+'.join(str(len(block)) for block in partition.split('|'))
        labels = partition.replace('|', r'\mid')
        assert f'{t}&{D}&{labels}&{sizes}' + r'\\' in family
        i,P,Q,tests = WITNESSES[t]
        row = f'{t}&{i}&{P}&{Q}&' + ','.join(map(str,tests))
        assert compact(row) + r'\\' in two
        assert '(' + ','.join(result['bits']) + ')' in two
        sieves = [','.join(map(str,group)) for group in result['sieves']]
        assert f'{t}&' + '&'.join(sieves) + r'\\' in two
    for m in (510,546):
        assert compact(','.join(map(str, NORMS[m]))) in compact(section('10'))
    columns = [[],[]]
    for line in section('APPENDIX').splitlines():
        if not (line.startswith('$') and line[1:2].isdigit() and '&' in line):
            continue
        cells = compact(line).removesuffix(r'\\').split('&')
        assert len(cells) == 8
        for column, group in zip(columns, (cells[:4], cells[4:]), strict=True):
            if any(group):
                p, a, b, norm = map(int,group)
                assert norm == a*a-97566*b*b
                column.append((p,a,b))
    assert columns[0]+columns[1] == NORMS[97566]
    print('PASS Sections 7-10 and appendix, four parameter rows, witnesses, sieves and 42 norm relations')


def rank_one_count():
    """Reconcile the two searches by twist, including their overlap."""
    with (ROOT/'quartics.csv').open(newline='') as file:
        quartics = list(csv.DictReader(file))
    records = json.loads((ROOT/'points.json').read_text(encoding='utf8'))
    tex = ''.join((ROOT/'multiplicities.tex').read_text(encoding='utf8').split())
    vertices = {}
    examples = {}
    def check(D, primes, x, y):
        assert 3*prod(primes) == D and graph(*family(primes))[1] == [1]
        assert y*y == x*(x*x-248*D*x+16*D*D) and y
        z = x/D
        assert z>0 and all(isqrt(n)**2 == n for n in (z.numerator, z.denominator))
        assert vertices.setdefault(D,len(primes)) == len(primes)
    for row in quartics:
        D,t,w,p = (int(row[key]) for key in ('D','t','w','p'))
        primes = [p] + list(map(int,row['other_primes'].split()))
        check(D,primes,Fraction(D,t*t),Fraction(D*D*w,t**3))
        examples.setdefault(len(primes),(t,D))
    for k,(t,D) in examples.items():
        count = list(vertices.values()).count(k)
        assert f'{k}&{count}&{t}&{D}' + r'\\' in tex
    path = {int(row[0]) for row in records}
    assert len(vertices) == len(quartics) == 308 and len(path) == len(records) == 15
    assert path.intersection(vertices) == {129, 1281, 985089}
    for D, _, point, _ in records:
        assert D % 3 == 0 and 0 < D < 10**6
        check(D,list(factors(D//3)),*map(Fraction,point))
    counts = [list(vertices.values()).count(k) for k in range(1, 6)]
    assert counts == [13, 119, 149, 36, 3] and sum(counts) == len(vertices) == 320
    saved = [json.loads(t)[0] for t in (ROOT/'sage_family.jsonl').read_text().splitlines()]
    assert sorted(vertices) == sorted(saved)
    assert '308+15-3=320' in tex and '13have$N$primeand307have$N$composite' in tex
    print('PASS 320 distinct rank-one certificates, counts by number of primes in N', counts)


def run(cmd, expected):
    # Avoid shell redirection and platform-specific newline or encoding issues.
    output = subprocess.check_output([sys.executable, '-I', '-B', *cmd.split()],
                                     text=True, encoding='utf8', cwd=ROOT)
    if expected:
        assert output == (ROOT/expected).read_text(encoding='utf8'), cmd
    if not cmd.endswith('--csv') and cmd != 'finite_fibres.py':
        assert output.splitlines()[-1].startswith('PASS:'), cmd
    print('PASS', cmd, flush=True)


def certificates():
    # Cross-check the printed rational numbers, orders, classes and dependencies
    # in Section 23 against the raw records and independently computed Sage log.
    tex = (ROOT/'multiplicities.tex').read_text(encoding='utf8').split(r'\topic{23 ')[1]
    tex = tex.split(r'\topic{APPENDIX')[0]
    text = ''.join(tex.split())
    with (ROOT/'rank3.csv').open() as handle:
        rows = list(csv.reader(handle))[1:]
    log = (ROOT/'sage_rank3.jsonl').read_text().splitlines()
    finite = [json.loads(t) for t in (ROOT/'finite_fibres.jsonl').read_text().splitlines()]
    digits = [[], []]
    for j, (row, saved) in enumerate(zip(rows, log, strict=True)):
        D, *coords = map(int, row)
        inputs = list(zip(coords[::2], coords[1::2], strict=True))
        p, qs, images, k, l, sizes, matches = check(D, inputs)
        b = 2**len(qs)
        assert json.loads(saved) == [D, [[0]+k, [0]+l], list(sizes),
                                      [4, 2*b, 2, 2, b, 4], [8, 4*b, 16, 16, 8*b, 32], list(matches)]
        # These kernels were found by reductions and actual rational preimages.
        assert D == finite[j]['D']
        boxes = list(finite[j]['membership'].values())
        assert boxes[0]['cokernel_order_if_rank3'] == 2*b
        for slot, dep in zip(boxes[1:], (k, l), strict=True):
            found = [int(bits[::-1], 2) for bits, item in slot['detail'].items()
                     if item[0] == 'preimage']
            assert sorted(found) == dep
        if j >= 4:
            continue
        label = ['I', 'II', 'III', 'IV'][j]
        name = ['neither', 'firstonly', 'secondonly', 'both'][matches[0]+2*matches[1]]
        line = '&'.join(map(str, (label, D, p, *qs, *sizes, name))) + r'\\'
        assert line in text, line
        for n, ((u, v), pair) in enumerate(zip(inputs, images[2:], strict=True), 3):
            line = '&'.join(map(str, (label if n == 3 else '', n, u, v, *pair))) + r'\\'
            assert line in text, line
        for i, dep in enumerate((k, l)):
            assert len(dep) < 2
            digits[i].append(''.join(str(t+1) for t in range(5) if dep and dep[0] & (1 << t)) or '-')
    for x, digit in zip(('x-4D', 'x-64D'), digits, strict=True):
        assert (x + '&' + '&'.join(digit)) in text
    print('PASS Section 23 tables, finite-field witnesses and six saved Sage records')


if __name__ == '__main__':
    tests = [('rank3.py', 'rank3_expected.txt'), ('verify.py', 'expected.txt'),
             ('degree16.py', None), ('degree16.py --all', 'degree16_expected.txt'),
             ('residues.py', 'residues_expected.txt'), ('residues.py --csv', 'quartics.csv'),
             ('lifts.py', 'lifts_expected.txt'), ('lifts.py --csv', 'lifts.csv'),
             ('profiles.py', 'profiles_expected.txt'), ('finite_fibres.py', 'finite_fibres.jsonl')]
    for job, result in tests:
        run(job, result)
    early_tables((ROOT/'multiplicities.tex').read_text(encoding='utf8'))
    rank_one_count()
    certificates()
    print('PASS all ten runs and printed certificates in Sections 23-25')
