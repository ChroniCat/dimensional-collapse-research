"""Pack round-seven comparisons into a standalone research page."""
import argparse
import csv
import json
from pathlib import Path
from solver.material import sphere


def pack(folder):
    def read(name):
        with (folder/('axis_'+name+'.csv')).open(encoding='utf8') as stream:
            return list(csv.DictReader(stream))
    summary=[r for r in read('contact_summary') if r['control']=='main' and float(r['step'])==.00025]
    history=read('contact_history')
    points=read('contact_points')
    links=read('contact_links')
    dwell=read('contact_residence')
    cases=[]
    for s in summary:
        p=float(s['power'])
        frames=[r for r in history if float(r['power'])==p]
        row=min(frames,key=lambda r:float(r['smallest']))
        frame=int(row['frame'])
        coords=sorted([r for r in points if float(r['power'])==p and int(r['frame'])==frame],
                      key=lambda r:int(r['node']))
        if len(coords)!=55:
            raise ValueError('Missing minimum-frame nodes')
        t=float(row['proper'])
        edges=[[int(r['i']),int(r['j'])] for r in links if float(r['power'])==p and
               (float(r['broken_at'])<0 or t<float(r['broken_at'])-1e-11)]
        duration=next(r for r in dwell if float(r['power'])==p and float(r['step'])==.00025
                      and r['control']=='main' and float(r['threshold'])==.05)
        cases.append(dict(p=p,t=t,axes=[float(row[k]) for k in ('x','y','z')],
                          minimum=float(row['smallest']),broken=int(row['broken']),
                          groups=int(row['components']),largest=int(row['largest']),
                          q=[[float(r[k]) for k in ('x','y','z')] for r in coords],edges=edges,
                          duration=float(duration['connected_two'])))
    quantum=[{k:float(v) for k,v in r.items()} for r in read('minimal_stress')]
    finite=[{k:float(v) for k,v in r.items()} for r in read('sync_minimum')]
    return dict(cases=cases,layers=sphere().layers.tolist(),quantum=quantum,finite=finite)


def run(folder):
    folder=Path(folder)
    template=Path(__file__).with_suffix('.html').read_text(encoding='utf8')
    old=Path(__file__).with_name('axis_lab.html').read_text(encoding='utf8')
    style=old.split('<style>',1)[1].split('</style>',1)[0]
    data=json.dumps(pack(folder),ensure_ascii=False,separators=(',',':'),allow_nan=False)
    output=template.replace('__STYLE__',style).replace('__DATA__',data)
    (folder/'axis_round7.html').write_text(output,encoding='utf8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results'))
    run(parser.parse_args().output)
