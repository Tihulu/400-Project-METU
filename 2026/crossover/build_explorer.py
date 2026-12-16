"""Rebuild the self-contained Crossover.html from the recorded CSV tables."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "explorer"


def typed(x):
    if not x:
        return None
    try:
        return int(x)
    except ValueError:
        try:
            return float(x)
        except ValueError:
            return x


def table(name, keys=None):
    with (HERE / 'data' / (name + '.csv')).open(encoding='utf-8', newline='') as f:
        return [{k: typed(v) for k, v in row.items() if not keys or k in keys}
                for row in csv.DictReader(f)]


def build():
    data = {k: table(k) for k in ('dense', 'sparse', 'classical', 'search', 'anchors')}
    assert [len(x) for x in data.values()] == [10, 10, 24, 20, 20]
    data['host'] = table('host')
    data['unreduced'] = table('unreduced')
    assert len(data['unreduced']) == 10 and all(r['N']+1 == r['d'] for r in data['unreduced'])
    data['exact'] = [r for r in table('exact') if r['step'] == 10]
    data['first'] = [r for r in table('first_step') if r['axis'] == 'u']
    assert all(r['hits'] + r['lost'] == r['ever'] and r['shots'] ==
               10 * (4 * r['d'] * r['per_probe'] + 9216) for r in data['search'])
    page = (SRC / 'page.html').read_text(encoding='utf-8')
    page = page.replace('@@CSS@@', (SRC / 'style.css').read_text(encoding='utf-8'))
    page = page.replace('@@JS@@', (SRC / 'study.js').read_text(encoding='utf-8'))
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    page = page.replace('@@TABLES@@', raw.replace('<', r'\u003c'))
    for factor, err_label, hit_label in [(1., '@@ORIG@@', '@@BASEHITS@@'), (.125, '@@SMALL@@', '@@NEWHITS@@')]:
        (ctrl,) = [t for t in table('radius') if t['mode'] == 221 and t['d'] == 64 and t['radius_factor'] == factor]
        (obs,) = [t for t in table('pilot') if t['mode'] == 221 and t['d'] == 64 and t['factor'] == factor]
        page = page.replace(err_label, format(ctrl['rel_error'], '.2%' if factor == 1 else '.3%'))
        page = page.replace(hit_label, f"{obs['hits']}/{obs['n']}")
    assert '@@' not in page
    target = HERE / 'Crossover.html'
    target.write_text(page, encoding='utf-8')
    print(target.name, target.stat().st_size, 'bytes')


if __name__ == '__main__':
    build()
