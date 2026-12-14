"""Embed scientific data into a fully offline, dependency-free research viewer."""
import argparse
import csv
import json
from pathlib import Path


def rows(path):
    values=list(csv.DictReader(path.open()))
    return [{k:float(v) if k!='evidence' and k!='gate' else v for k,v in r.items()} for r in values]


def run(output):
    out=Path(output)
    history=rows(out/'radion_capture_history.csv')
    slim=[{k:r[k] for k in ('tau','radius_ratio','radius_m','energy')} for r in history]
    kasner=[r for r in rows(out/'compact_kasner_history.csv') if r['case']==0]
    payload=dict(capture=slim,kasner=kasner,gates=rows(out/'radion_capture_gates.csv'),
                 target=rows(out/'string_target_states.csv'))
    text=Path(__file__).with_suffix('.html').read_text(encoding='utf-8')
    text=text.replace('__DATA__',json.dumps(payload,ensure_ascii=False,separators=(',',':'),allow_nan=False))
    (out/'sustained_dimension.html').write_text(text,encoding='utf-8')
    print('sustained_dimension.html:',len(slim),'radion frames,',len(kasner),'Kasner frames; no network dependencies')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='results');run(p.parse_args().output)
