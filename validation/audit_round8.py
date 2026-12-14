"""Joint round-eight audit, including exact intervals in the offline page.

Each route is checked by its independent auditor. The page payload is then
compared with every source CSV field it embeds; FCC labels are reconstructed
from integer coordinates. The page builder is never imported. Certificate
strings and their outward 12-place display rounding are checked with exact
Fractions, since binary64 collapses the finest nonzero interval.
"""
import argparse
import csv
from decimal import Decimal,InvalidOperation
from fractions import Fraction
from importlib import import_module
from itertools import product
import json
from math import isfinite
from pathlib import Path
import re

from validation.audit import require


TABLES = {
    'optics_history':34, 'optics_points':1870, 'optics_focus':18,
    'constitutive_slab':78, 'constitutive_bounds':24,
    'constitutive_equilibria':30, 'constitutive_lattice':84,
    'phase_certificate':3, 'phase_connection':25, 'phase_charge':10,
    'radial_stress':72, 'radial_fall':122, 'radial_coefficients':10,
    'radial_convergence':50, 'radial_cutoff':130, 'radial_comparison':19,
    'radial_conservation':18, 'radial_asymptotic':24, 'radial_zero':3,
}


def table(folder,name):
    with (Path(folder)/('axis_'+name+'.csv')).open(encoding='utf8',newline='') as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        require(bool(fields) and len(set(fields))==len(fields),name+' unique CSV fields')
        rows = list(reader)
    require(len(rows)==TABLES[name],name+' record count')
    for row in rows:
        require(None not in row and all(v is not None and v!='' for v in row.values()),
                name+' complete CSV record')
        for value in row.values():
            require(Decimal(value).is_finite(),name+' finite CSV value')
    return rows


def numeric(rows):
    values = [{key:float(value) for key,value in row.items()} for row in rows]
    require(all(isfinite(v) for row in values for v in row.values()),'finite binary64 data')
    return values


def manifest(folder):
    """Count actual records, independently of any generator's summary."""
    folder = Path(folder)
    found = {p.stem.removeprefix('axis_')
             for prefix in ('optics','constitutive','phase','radial')
             for p in folder.glob('axis_'+prefix+'_*.csv')}
    require(found==set(TABLES),'nineteen round-eight tables, without missing or extra route tables')
    counts = {name:len(table(folder,name)) for name in TABLES}
    print('Round-eight manifest:',len(counts),'tables,',sum(counts.values()),'records')
    return counts


def page(folder):
    folder = Path(folder)
    html = (folder/'axis_round8.html').read_text(encoding='utf8')
    require(not re.search(r'__[A-Z][A-Z_0-9]*__',html),'no unreplaced page placeholders')
    marker = 'const DATA='
    require(html.count(marker)==1,'one embedded data payload')

    def unique_keys(pairs):
        result = dict(pairs)
        require(len(result)==len(pairs),'unique JSON object keys')
        return result

    def bad_number(value):
        raise AssertionError('nonfinite JSON constant: '+value)

    payload = html.split(marker,1)[1].lstrip()
    data,end = json.JSONDecoder(object_pairs_hook=unique_keys,
                               parse_constant=bad_number).raw_decode(payload)
    require(payload[end:].lstrip().startswith(';'),'properly terminated JSON payload')
    require(set(data)=={'frames','layers','focus','slabs','bounds','equilibria',
                        'quantum','fall','certificates','charges'},'page data schema')

    def finite(value):
        if isinstance(value,dict):
            for child in value.values():
                finite(child)
        elif isinstance(value,list):
            for child in value:
                finite(child)
        elif isinstance(value,str):
            require(Decimal(value).is_finite(),'finite decimal JSON string')
        else:
            require(type(value) in (int,float) and isfinite(value),'finite JSON number')
    finite(data)

    # Exact integer FCC cut, in the original lexical node order. Layer tests
    # square the rational radii .52 and .78; no lattice solver is consulted.
    labels = [q for q in product(range(-3,4),repeat=3)
              if sum(q)%2==0 and sum(v*v for v in q)<=9]
    require(len(labels)==55,'independent FCC node count')
    radii = [sum(v*v for v in q) for q in labels]
    layers = [0 if 10000*r<9*52**2 else 1 if 10000*r<9*78**2 else 2 for r in radii]
    require(all(type(v) is int for v in data['layers']) and data['layers']==layers,
            'all 55 independent layer identities')
    require([layers.count(i) for i in range(3)]==[13,6,36],'FCC layer populations')

    histories = numeric(table(folder,'optics_history'))
    points = numeric(table(folder,'optics_points'))
    nodes = {(int(r['frame']),int(r['node'])):r for r in points}
    require(len(nodes)==len(points)==1870 and
            set(nodes)==set(product(range(34),range(55))),'complete optical node index')
    require([r['frame'] for r in histories]==list(range(34)),'ordered optical frame index')
    require(isinstance(data['frames'],list) and len(data['frames'])==34,'34 displayed frames')
    for frame,(shown,history) in enumerate(zip(data['frames'],histories)):
        require(set(shown)=={'history','fermi','camera','times','frequency'},'optical frame schema')
        require(shown['history']==history,'all optical history fields preserved')
        rows = [nodes[frame,i] for i in range(55)]
        expected = {
            'fermi':[[r[k] for k in ('fermi_x','fermi_y','fermi_z')] for r in rows],
            'camera':[[r[k] for k in ('u','v')] for r in rows],
            'times':[r['tau'] for r in rows],
            'frequency':[r['frequency'] for r in rows],
        }
        for key,values in expected.items():
            require(shown[key]==values,'all 55 optical '+key+' values and their order')
        require(all(t<history['received'] for t in shown['times']) and
                all(v>0 for v in shown['frequency']),'causal emission and positive frequency')

    sources = {
        'focus':'optics_focus', 'slabs':'constitutive_slab',
        'bounds':'constitutive_bounds', 'equilibria':'constitutive_equilibria',
        'quantum':'radial_stress', 'fall':'radial_fall', 'charges':'phase_charge',
    }
    for key,name in sources.items():
        expected = numeric(table(folder,name))
        require(data[key]==expected,'page exact complete '+name+' CSV comparison')
        require(all(type(value) in (int,float) for row in data[key] for value in row.values()),
                'numeric dataset remains numeric: '+key)

    # Preserve every source digit first; then independently perform directed
    # decimal rounding via rational floor/ceiling, without Decimal.quantize.
    certificates = table(folder,'phase_certificate')
    require(len(data['certificates'])==3,'three displayed exact certificates')
    require([r['degree'] for r in certificates]==['48','64','80'],'ordered certificate degrees')
    scale = 10**12
    for shown,source in zip(data['certificates'],certificates):
        require(set(shown)==set(source)|{'display_lower','display_upper'},'certificate display schema')
        require(all(type(v) is str for v in shown.values()),'certificate precision stays in strings')
        require({k:shown[k] for k in source}==source,'all source certificate digits preserved')
        lo,hi = Fraction(source['det_lower']),Fraction(source['det_upper'])
        require(Fraction(-22254,1000)<lo<hi<Fraction(-22253,1000),
                'nonempty exact rational certificate, excluding zero')
        require(Fraction(source['max_tail'])>0 and Fraction(source['min_tail_margin'])>0,
                'positive exact certificate control values')
        display_lo,display_hi = shown['display_lower'],shown['display_upper']
        require(all(re.fullmatch(r'-?\d+\.\d{12}',v) for v in (display_lo,display_hi)),
                'exactly twelve decimal places in the shown interval')
        lower = Fraction((lo*scale).numerator//(lo*scale).denominator,scale)
        upper = Fraction(-((-hi*scale).numerator//(-hi*scale).denominator),scale)
        require(Fraction(display_lo)==lower and Fraction(display_hi)==upper,
                'independent rational outward display rounding')
        require(lower<=lo<hi<=upper<0,'display enclosure contains the full exact interval')
    require('归一化连接矩阵' in html and 'det Ĉ' in html and '(1/2)' in html,
            'page identifies the positive-factor normalized determinant')
    print('Offline round-eight payload passed: 34 frames (1870 nodes), all embedded '
          'numeric CSV rows, 55 FCC layers and 3 exact decimal certificates')


def audit(folder):
    folder = Path(folder)
    modules = ('audit_axis_optics','audit_axis_constitutive','audit_axis_phase','audit_axis_radial')
    try:
        counts = manifest(folder)
        for name in modules:
            import_module('validation.'+name).audit(folder)
        page(folder)
    except (ValueError,KeyError,IndexError,TypeError,OSError,ImportError,InvalidOperation) as error:
        raise AssertionError('Round-eight audit failed: '+str(error)) from error
    result = dict(tables=len(counts),rows=sum(counts.values()),page='axis_round8.html')
    print('Round 8 passed: four independent route audits and the standalone page;',result)
    return result


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
