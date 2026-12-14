"""Pack the regular-axis research data into one offline interactive page."""
import argparse
import csv
import json
from pathlib import Path


def pack(folder):
    def table(name):
        with (folder/('axis_'+name+'.csv')).open(encoding='utf8') as stream:
            return list(csv.DictReader(stream))
    nodes=table('material_nodes')
    reps=sorted({int(r['representative']) for r in nodes})
    mapping=[[reps.index(int(r['representative'])),*[int(r[k]) for k in ('sx','sy','sz','layer')],
              *[float(r[k]) for k in ('x0','y0','z0')]] for r in nodes]
    hist=table('material_history')
    pts={(float(r['omega']),int(r['frame']),int(r['node'])):r for r in table('material_points')}
    links,dwell=table('material_links'),table('material_residence')
    materials=[]
    for w in (.5,2.,8.):
        frames=[]
        for r in hist:
            if float(r['omega']) != w:
                continue
            data=[float(pts[w,int(r['frame']),i][k]) for i in reps for k in ('x','y','z')]
            raw=[round(v*1e6) for v in data]
            if max(abs(v/1e6-q) for v,q in zip(raw,data))>5.00001e-7:
                raise ArithmeticError('Point precision')
            frames.append(dict(t=float(r['proper']),p=raw,
                               ax=[float(r[k]) for k in ('x','y','z')],
                               minimum=float(r['smallest']),
                               broken=int(r['broken']),groups=int(r['components']),largest=int(r['largest'])))
        entry=dict(w=w,frames=frames,
                   edges=[[int(r['i']),int(r['j']),float(r['broken_at'])] for r in links if float(r['omega'])==w],
                   dwell=[[float(r[k]) for k in ('threshold','one','two','three')]
                          for r in dwell if float(r['omega'])==w and float(r['step'])==.00025 and r['control']=='main'])
        entry['thin']=min(range(len(frames)),key=lambda i:frames[i]['minimum'])
        materials.append(entry)
    const=next(r for r in table('quantum_constants') if float(r['split'])==.01)
    vectors=[[int(r['j']),int(r['n']),float(r['eigen']),int(r['physical'])] for r in table('stability_vector')]
    finite=[[float(r[k]) for k in ('spacing','X','Y','Z')] for r in table('finite')]
    return dict(nodes=mapping,materials=materials,A=float(const['A']),B=float(const['B']),
                vectors=vectors,finite=finite)


def run(folder):
    folder=Path(folder)
    template=Path(__file__).with_suffix('.html').read_text(encoding='utf8')
    payload=json.dumps(pack(folder),ensure_ascii=False,separators=(',',':'),allow_nan=False)
    (folder/'axis_lab.html').write_text(template.replace('__DATA__',payload),encoding='utf8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results'))
    run(parser.parse_args().output)
