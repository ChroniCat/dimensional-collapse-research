"""Reproduce the round-ten mechanisms and offline viewer from source."""
import argparse
from pathlib import Path

from experiments.casimir_stabilization import run as casimir
from experiments.compact_kasner import run as kasner
from experiments.radion_capture import run as capture
from experiments.string_quench import run as quench
from experiments.string_target_probe import run as target_probe
from experiments.sustained_lab import run as viewer


def run(output):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    for task in [casimir,kasner,capture,quench,target_probe,viewer]:task(output)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='results');run(p.parse_args().output)
