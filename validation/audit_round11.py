"""Round-eleven independent table audits and reproducibility manifest.

Analytic bounds, floating verification, and unresolved physical projections
are kept separate.  Hashes cover files, not claims of full quantum gravity.
"""
import argparse
import csv
import hashlib
import json
from math import isfinite
from pathlib import Path

from validation.audit_lightcone_constraints import audit as lightcone
from validation.audit_quench_state_transfer import audit as transfer
from validation.audit_local_dimension_probe import audit as local_probe
from validation.audit_null_waveguide import audit as waveguide
from validation.audit_ramond_multiplet_gap import audit as ramond


PREFIXES=('lightcone_','quench_state_','local_probe_','null_waveguide_','ramond_multiplet_')


def audit(folder='results',write_report=False,compare_with=None):
    folder=Path(folder)
    results=dict(lightcone=lightcone(folder),state_transfer=transfer(folder),
                 local_observations=local_probe(folder),target_channel=waveguide(folder),
                 ramond_heavy_multiplet=ramond(folder))
    files=sorted(p for p in folder.iterdir()
                 if p.suffix=='.csv' and p.name.startswith(PREFIXES))
    rows=0
    for file in files:
        assert b'\r' not in file.read_bytes(),file.name
        with file.open(encoding='utf-8',newline='') as stream:
            table=list(csv.DictReader(stream))
        rows+=len(table)
        for row in table:
            for value in row.values():
                try:
                    number=float(value)
                except ValueError:
                    continue
                assert isfinite(number),(file.name,value)
    assert len(files)==20 and rows==323,(len(files),rows)
    figure=folder/'round11-overview.svg'
    assert figure.is_file() and '<svg' in figure.read_text(encoding='utf-8')
    results.update(tables=len(files),rows=rows,artifacts=len(files)+1,
                   date='2026-12-15',
                   proof_scope={
                       'classical_string':'improved constraints; consistent bosonic subsector; periodic longitudinal completion',
                       'quantum_circle':'full Y boson and auxiliary Ramond heavy multiplet Fock; out-vacuum orthogonal compression; not heterotic BRST',
                       'state_transfer':'specified auxiliary initial states; exact modes and infinite-product tails',
                       'target_channel':'fixed Dirac mass profile; positive-p band; conserved light-front norm; all-future bound',
                       'local_probe':'compact field CAR response at free endpoints; conditional KK/potential budget',
                       'gravity':'linear Yukawa source has growing stress; simple pp-wave completion excluded',
                       'numerics':'floating checks plus analytic inequalities, not interval-certified trajectories'})
    results['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files+[figure]}
    if compare_with is not None:
        other=Path(compare_with)
        for file in files+[figure]:
            assert file.read_bytes()==(other/file.name).read_bytes(),file.name
        results['isolated_rebuild']=dict(artifacts=len(files)+1,byte_identical=True)
    if write_report:
        (folder/'round11-verification.json').write_text(
            json.dumps(results,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('Round 11 audit passed:',len(files),'tables,',rows,'rows')
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',nargs='?',default='results')
    parser.add_argument('--write-report',action='store_true')
    parser.add_argument('--compare-with',type=Path)
    args=parser.parse_args()
    audit(args.folder,args.write_report,args.compare_with)
