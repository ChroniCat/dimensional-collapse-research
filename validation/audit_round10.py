"""Saved-data audit for round ten; numerical checks are not interval proofs."""
import argparse
import csv
import hashlib
import json
from math import exp, isfinite, log, pi
from pathlib import Path

from validation.audit_casimir_stabilization import audit as casimir_audit
from validation.audit_compact_kasner import audit as kasner_audit
from validation.audit_string_target_probe import audit as target_audit


def read(folder,name):
    rows=list(csv.DictReader((folder/name).open()))
    for row in rows:
        for value in row.values():
            try: x=float(value)
            except ValueError: continue
            assert isfinite(x),(name,value)
    return rows


def audit(folder,write_report=False):
    folder=Path(folder)
    results=dict(casimir=casimir_audit(folder),kasner=kasner_audit(folder),target_probe=target_audit(folder))
    h=read(folder,'radion_capture_history.csv');g=read(folder,'radion_capture_gates.csv')
    assert len(h)==605 and len(g)==2
    last_time=-1.;last_energy=float('inf');max_constraint=0.
    for row in h:
        x={k:float(v) for k,v in row.items()}
        assert x['tau']>last_time and x['energy']<=last_energy*(1+2e-10)
        last_time=x['tau'];last_energy=x['energy']
        defect=abs(x['hubble']**2-x['velocity']**2-x['U'])/max(x['energy'],1e-20)
        max_constraint=max(max_constraint,defect)
        assert defect<2e-14
        assert abs(x['radius_ratio']-exp(x['u']))<2e-12*max(1,x['radius_ratio'])
        # Independent direct theta sum for the selected probe on stored frames.
        a=x['alpha'];s=sum(exp(-a*n*n) for n in range(1,100))
        w=sum(n*n*exp(-a*n*n) for n in range(1,100))
        ds=2+4*a*w/(1+2*s)
        assert abs(ds-x['spectral_dimension'])<5e-12
        for gate in g:
            if x['tau']>=float(gate['strict_time']):
                assert x['energy']<float(gate['energy_cap'])
                assert x['radius_ratio']<float(gate['radius_upper_ratio'])
    controls=read(folder,'radion_capture_controls.csv')
    errors={k:max(abs(float(r[k])) for r in controls) for k in controls[0] if k!='tau'}
    assert errors['independent_u_difference']<2e-9
    assert errors['independent_velocity_difference']<2e-9
    assert errors['independent_relative_friedmann']<2e-8
    assert errors['refined_u_difference']<2e-9
    assert errors['refined_velocity_difference']<2e-9
    for gate in g:
        assert float(gate['strict_margin'])>0
        assert abs(float(gate['energy_cap'])-float(gate['energy'])-float(gate['strict_margin']))<1e-16
    shots=read(folder,'radion_capture_shooting.csv')
    captured=[float(r['initial_velocity']) for r in shots if int(r['captured'])]
    assert captured==[-35.1,-40.,-60.,-100.,-200.,-400.,-600.,-621.]
    boundaries=read(folder,'radion_capture_separatrices.csv')
    for side in [1,-1]:
        vs=[float(r['velocity_threshold']) for r in boundaries if int(r['side'])==side]
        assert max(vs)-min(vs)<1e-5
    results['capture']=dict(tables=5,rows=len(h)+len(g)+len(controls)+len(shots)+len(boundaries),
                            direct_constraint_error=max_constraint,**errors,
                            proof_scope='analytic capture basin and conditional invariant-set theorem; decimal trajectory not interval certified')
    cc=read(folder,'string_quench_central_charge.csv')
    for row in cc:
        assert abs(float(row['central_charge_transfer'])-1.5)<1e-13
        assert float(row['large_spatial_initial'])==3 and float(row['large_spatial_final'])==2
        assert float(row['target_spatial_initial'])==9 and float(row['target_spatial_final'])==8
    sh=read(folder,'string_quench_history.csv')
    for row in sh:
        t,s,lm,phi,gs,lw=map(float,row.values())
        assert abs(lm-2*(t+s))<2e-13
        assert abs(phi-log(1e-6)-s/2)<2e-13
        assert abs(gs/exp(phi)-1)<2e-14
        assert abs(lw+.5*(log(2)+lm))<2e-13
    winding=read(folder,'string_quench_winding.csv')
    assert len(winding)==728
    for row in winding:
        w=list(map(int,row['winding'].split(',')))
        assert float(row['alpha_mass2_lower'])==16*sum(x*x for x in w)-3>=13
    modes=read(folder,'string_quench_oscillator.csv')
    for row in modes:
        t,y,v,m,e,a,limit,ad=map(float,row.values())
        assert abs(m/exp(t)-1)<2e-14
        assert abs(e-.5*(v*v+m*m*y*y))<1e-10
        assert abs(a-e/m)<2e-13
        if t>=6: assert abs(a/limit-1)<.003
    sg=read(folder,'string_quench_gates.csv')
    for row in sg:
        threshold=float(row['worldsheet_mass_threshold']);gate=float(row['target_time_gate'])
        assert abs(gate-(.5*log(threshold)+10))<2e-13
    results['string']=dict(tables=5,rows=len(cc)+len(sh)+len(winding)+len(modes)+len(sg),
                           proof_scope='specified worldsheet model; six spectator compact dimensions; late endpoint, not finite-time removal')
    files=sorted([p for p in folder.iterdir() if p.name.startswith(('casimir_','compact_kasner_',
                   'radion_capture_','string_quench_','string_target_')) and p.suffix=='.csv'])
    results['tables']=len(files);results['rows']=sum(len(read(folder,p.name)) for p in files)
    results['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    results['viewer']=dict(logic='Node VM data/control check available',
                           rendering='not verified here: installed Chromium wrapper lacks the browser executable',
                           browser_check='optional validation/check_sustained_lab.py')
    if write_report:
        (folder/'round10-verification.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
    print('Round 10 audit passed:',results['tables'],'tables,',results['rows'],'rows')
    print('Capture independent representation:',errors)
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder',nargs='?',default='results')
    p.add_argument('--write-report',action='store_true');a=p.parse_args();audit(a.folder,a.write_report)
