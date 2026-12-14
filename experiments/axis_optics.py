"""Reproduce direct retarded images and their analytic near-focus scaling."""
import argparse
from math import pi
from pathlib import Path
import numpy as np

from experiments.run import write
from solver.axis_finite import initial_points
from solver.axis_optics import image,focus_coefficients
from solver.axis_sync import synchronize
from solver.material import sphere


def run(folder):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    labels=sphere().q0
    spacing,angle=.001,.05
    starts=initial_points(labels,spacing)
    clock=np.unique(np.r_[np.linspace(0,pi,33),1.639011])
    history,points=[],[]
    for frame,time in enumerate(clock):
        ray=image(labels,spacing,time,angle,starts=starts)
        simultaneous=synchronize(labels,spacing,time,starts=starts)
        minor,major=ray['rms']
        history.append(dict(frame=frame,proper=time,emitted=ray['emitted'],received=ray['received'],
                            spacing=spacing,angle=angle,minor=minor,major=major,aspect=ray['aspect'],
                            emission_span=ray['emission_span'],frequency_min=min(ray['frequency']),
                            frequency_max=max(ray['frequency']),
                            residual=ray['residual'],null_norm=ray['null_norm'],
                            fermi_X=simultaneous['principal'][0],
                            fermi_Y=simultaneous['principal'][1],
                            fermi_Z=simultaneous['principal'][2]))
        for n,(event,sky,pixel,freq,fermi,shift) in enumerate(zip(ray['events'],ray['skies'],ray['pixels'],
                                      ray['frequency'],simultaneous['q'],simultaneous['shifts'])):
            points.append(dict(frame=frame,node=n,tau=event[0],p=event[1],q=event[2],phi=event[3],
                               sky_p=sky[0],sky_q=sky[1],sky_phi=sky[2],u=pixel[0],v=pixel[1],
                               frequency=freq,fermi_x=fermi[0],fermi_y=fermi[1],fermi_z=fermi[2],
                               fermi_tau=ray['emitted']+shift))
    write(folder,'axis_optics_history',history)
    write(folder,'axis_optics_points',points)
    scaling=[]
    for angle in (.025,.05,.1):
        c=focus_coefficients(angle)
        for a in (.01,.003,.001,.0003,.0001,.00001):
            ray=image(labels,a,pi/2,angle)
            scaling.append(dict(angle=angle,spacing=a,received=ray['received'],
                                horizontal=ray['rms'][1]/a,vertical=ray['rms'][0]/a**2,
                                aspect_scaled=ray['aspect']/a,
                                predicted_horizontal=c['horizontal'],predicted_vertical=c['vertical'],
                                predicted_aspect=c['aspect'],predicted_frequency=c['frequency'],
                                frequency_min=min(ray['frequency']),frequency_max=max(ray['frequency']),
                                residual=ray['residual'],null_norm=ray['null_norm']))
    write(folder,'axis_optics_focus',scaling)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,default=Path('results'))
    run(cli.parse_args().output)
