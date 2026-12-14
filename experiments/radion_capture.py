"""Reproduce capture histories, saddle boundaries and strict numerical gates."""
import argparse
import csv
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from solver.casimir_stabilization import CasimirModel
from solver.effective_dimension import instantaneous_observables, lift_controls, radius_envelope
from solver.radion_capture import integrate, separatrix


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator='\n'); w.writeheader(); w.writerows(rows)


def run(output):
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    model = CasimirModel()
    sample = integrate(model)
    sol = sample['solution']
    times = np.unique(np.r_[0., np.geomspace(1e-5, 2000., 600),
                            [g['time'] for g in sample['gates']],
                            [g['time']+1 for g in sample['gates']]])
    history = []
    for t, y in zip(times, sol.sol(times).T):
        u, v, a, proper, loss = y
        U, Up, _ = model.potential(u)
        h = sqrt(v*v+U)
        history.append(dict(tau=t, u=u, velocity=v, radius_ratio=exp(u), U=U,
                            energy=v*v+U, hubble=h, log_scale_factor=a,
                            proper4_over_inverse_kappa=proper, energy_loss=loss,
                            energy_balance_relative=(v*v+U+loss-sample['initial_energy'])/sample['initial_energy'],
                            **instantaneous_observables(model.radius_m*exp(u), .1),
                            **lift_controls(u, v, h, Up, 1e-11, model.radius_m)))
    write(output/'radion_capture_history.csv', history)
    gates = []
    for g in sample['gates']:
        t = g['time']+1
        u, v = sol.sol(t)[:2]
        energy = v*v+model.potential(u)[0]
        bound = model.barrier_u if g['gate'] == 'barrier' else log(1.05)
        Rmax = model.radius_m*exp(bound)
        gates.append(dict(gate=g['gate'], equality_event=g['time'], strict_time=t,
                          u=u, velocity=v, energy=energy, energy_cap=g['threshold'],
                          strict_margin=g['threshold']-energy,
                          radius_upper_ratio=exp(bound), radius_upper_m=Rmax,
                          **radius_envelope(Rmax,100.),
                          momentum_green_relative_bound=np.pi**2*(.1*Rmax)**2/3,
                          evidence='floating point strict margin plus analytic invariant-set theorem'))
    write(output/'radion_capture_gates.csv', gates)
    shots=[]
    for vi in [-10.,-30.,-35.,-35.1,-40.,-60.,-100.,-200.,-400.,-600.,-621.,-622.,-800.]:
        shot=integrate(model,initial_velocity=vi,end_time=1200.,rtol=8e-10,atol=8e-12)
        ss=shot['solution']; u,v=ss.y[:2,-1]
        shots.append(dict(initial_velocity=vi,captured=int(shot['captured']),
                          sampled_minimum_u=float(min(ss.y[0])),final_u=u,final_velocity=v,
                          final_energy=v*v+model.potential(u)[0],
                          first_capture_event=min((g['time'] for g in shot['gates']),default=-1.)))
    write(output/'radion_capture_shooting.csv',shots)
    boundaries=[separatrix(model,side=s,displacement=d)
                for s in (1,-1) for d in (1e-4,1e-5,1e-6)]
    write(output/'radion_capture_separatrices.csv',boundaries)

    # An independent state representation evolves z=h+v, not sqrt(v^2+U).
    # This avoids subtracting two initially order-100 numbers: z starts near
    # 4e-10, initialized by rationalizing h+v. The Friedmann constraint is
    # tested after integration rather than built into this RHS.
    u0=log(100.); v0=-100.; h0=sqrt(v0*v0+model.potential(u0)[0])
    z0=model.potential(u0)[0]/(h0-v0)
    def independent(t,y):
        u,v,z=y;Up=model.potential(u)[1]
        return [v,2*v*v-2*z*v-Up/2,-2*v*z-Up/2]
    independent_sol=solve_ivp(independent,(0.,2000.),[u0,v0,z0],
                              method='DOP853',rtol=2e-12,atol=[2e-14,2e-14,2e-18],dense_output=True)
    if not independent_sol.success: raise RuntimeError(independent_sol.message)
    controls=[]
    refined=integrate(model,rtol=2e-12,atol=2e-14)
    for t in [0.,.001,.1,1.,10.,46.3,100.,242.5,500.,1000.,2000.]:
        u,v=sol.sol(t)[:2];ur,vr=refined['solution'].sol(t)[:2]
        ui,vi,zi=independent_sol.sol(t);hi=zi-vi
        ei=vi*vi+model.potential(ui)[0]
        controls.append(dict(tau=t,refined_u_difference=ur-u,refined_velocity_difference=vr-v,
                              independent_u_difference=ui-u,independent_velocity_difference=vi-v,
                              independent_relative_friedmann=(hi*hi-ei)/max(ei,1e-16)))
    write(output/'radion_capture_controls.csv',controls)
    print('radion capture: 5 tables,',sum(map(len,[history,gates,shots,boundaries,controls])),'rows')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='results');run(p.parse_args().output)
