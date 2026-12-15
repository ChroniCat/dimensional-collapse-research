"""Audit every target waveguide table, with an independent Bessel evolution."""
import argparse
import csv
import json
from pathlib import Path

from solver.null_waveguide import bessel_amplitude


def audit(directory='results'):
    directory=Path(directory)
    counts={}
    max_reference_error=0.
    max_normalization_error=0.
    max_dirac_residual=0.
    for name in ('out','propagation','counterterm','thresholds','dirac'):
        file=directory/f'null_waveguide_{name}.csv'
        with file.open(encoding='utf-8',newline='') as stream:
            rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
        if not rows:
            raise AssertionError(f'Empty table: {file}')
        counts[file.name]=len(rows)
        for row in rows:
            if name=='out':
                assert row['state_distance']<=row['state_distance_bound']<=row['coarse_state_bound']
                assert 0<row['fidelity_lower']<=row['fidelity']<=1
                max_normalization_error=max(max_normalization_error,abs(row['normalization']-1))
            elif name in ('propagation','counterterm'):
                independent=bessel_amplitude(row['epsilon_initial'],row['mass_ratio'])
                amplitude=complex(row['amplitude_real'],row['amplitude_imag'])
                max_reference_error=max(max_reference_error,abs(independent-amplitude))
                max_normalization_error=max(max_normalization_error,abs(row['final_norm']-1))
                assert row['amplitude_error']<=row['endpoint_bound']<=row['all_future_bound']
                assert row['leakage_probability']<=row['coarse_endpoint_bound']**2
                if name=='counterterm':
                    assert row['untuned_free_phase_error']>2-row['all_future_bound']
            elif name=='dirac':
                max_dirac_residual=max(max_dirac_residual,row['first_order_relative_residual'])
                assert row['good_plus_spin_norm']<1e-15
                assert row['source_axis_energy_at_g1']==row['Omega']**2/2
            else:
                assert row['endpoint_bound']<=row['coarse_endpoint_bound']<=row['all_future_bound']
    assert max_reference_error<2e-9
    assert max_normalization_error<2e-10
    assert max_dirac_residual<2e-8
    return dict(scope='Specified target scalar / Dirac good component; positive-p band; not full string BRST',
                tables=counts,rows=sum(counts.values()),
                max_bessel_vs_cauchy_error=max_reference_error,
                max_normalization_error=max_normalization_error,
                max_first_order_dirac_relative_residual=max_dirac_residual,
                analytic_statement='all-future compressed evolution error <= 6 epsilon0 / 5',
                verification='passed')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',nargs='?',default='results')
    args=parser.parse_args()
    print(json.dumps(audit(args.directory),indent=2))
