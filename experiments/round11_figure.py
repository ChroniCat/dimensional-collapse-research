"""One reproducible research figure from the round-eleven audited tables."""
import argparse
import csv
from math import log
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def run(folder):
    folder=Path(folder)
    def read(name):
        with (folder/name).open(encoding='utf-8',newline='') as stream:
            return list(csv.DictReader(stream))

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'svg.hashsalt':'dimensional-collapse-round11-v1'})
    fig,axes=plt.subplots(2,2,figsize=(12,8.5),layout='constrained')
    blue,orange,green='#2563a6','#d7651a','#14836b'
    ax=axes[0,0]
    rows=sorted((r for r in read('null_waveguide_propagation.csv')
                 if float(r['mass_ratio'])==2.),key=lambda r:1/float(r['epsilon_initial']))
    x=np.array([1/float(r['epsilon_initial']) for r in rows])
    ax.loglog(x,[float(r['amplitude_error']) for r in rows],'o-',color=blue,label='Cauchy evolution error')
    ax.loglog(x,[float(r['coarse_endpoint_bound']) for r in rows],'--',color=orange,label='Proved endpoint bound')
    ax.loglog(x,[float(r['all_future_bound']) for r in rows],':',color=green,label='Proved all-future bound')
    ax.set(title='A. Target Dirac channel: phase-sensitive error',
           xlabel=r'$\Omega_i/(\beta p)$   (final $\Omega=2\Omega_i$)',
           ylabel='Amplitude / operator-norm error')
    ax.legend(fontsize=8,loc='lower left')
    ax.grid(alpha=.15,which='both')

    ax=axes[0,1]
    rows=[r for r in read('quench_state_products.csv') if float(r['rate'])<=100]
    x=[float(r['rate']) for r in rows]
    ax.semilogx(x,[float(r['log_probability'])/log(10) for r in rows],'o-',color=blue,label='One real boson: nonzero modes')
    ax.semilogx(x,[float(r['auxiliary_combined_log_probability'])/log(10) for r in rows],'s--',color=orange,label='Boson + periodic fermion pairs')
    ax.set(title='B. Specified in vacuum does not always survive',
           xlabel=r'Worldsheet quench rate $\gamma$',ylabel=r'$\log_{10} P_{\rm out\ vacuum}$')
    ax.legend(fontsize=8,loc='lower left')
    ax.grid(alpha=.15)

    ax=axes[1,0]
    rows=read('quench_state_zero.csv')
    x=np.array([float(r['z']) for r in rows])
    ax.loglog(x,[float(r['vacuum_probability']) for r in rows],color=blue,lw=2,label='Exact finite initial ground')
    mask=x<=.01
    ax.loglog(x[mask],np.sqrt(2*np.pi*x[mask]),'--',color=orange,label=r'Small-$z$ limit $\sqrt{2\pi z}$')
    ax.axhline(1,color='#888888',lw=.7)
    ax.set(title='C. The zero mode needs its own preparation',
           xlabel=r'$z=M_i/\gamma$',ylabel='Out-ground probability')
    ax.legend(fontsize=8,loc='lower right')
    ax.grid(alpha=.15,which='both')

    ax=axes[1,1]
    rows=[r for r in read('local_probe_signals.csv') if int(r['noncompact'])==2]
    x=np.array([float(r['delay']) for r in rows])
    ax.plot(x,[float(r['position_response']) for r in rows],'o-',color=blue,label='2D endpoint: compact-pulse response')
    ax.plot(x,[float(r['final_lower']) for r in rows],'--',color=green,label='Analytic positive lower bound')
    ax.axhline(0,color=orange,lw=1.7,label='3D endpoint: exactly zero')
    ax.set(title='D. A finite local experiment distinguishes endpoints',
           xlabel=r'Delay $T$  ($a=1,\ \delta=1/2,\ L=4$)',
           ylabel='Signed CAR transfer amplitude')
    ax.legend(fontsize=8,loc='upper right')
    ax.grid(alpha=.15)
    fig.suptitle('Round 11 | Persistent channels, state selection, local observations',fontsize=16)
    fig.supxlabel('A: prescribed target mass background. B-C: auxiliary worldsheet Fock system. D: free target endpoints.\n'
                  'These panels do not constitute a complete interacting-string or gravitational proof.',fontsize=9)
    destination=folder/'round11-overview.svg'
    fig.savefig(destination,metadata={'Date':None,'Creator':'dimensional-collapse-research round11'})
    plt.close(fig)
    return destination


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results')
    print(run(parser.parse_args().output))
