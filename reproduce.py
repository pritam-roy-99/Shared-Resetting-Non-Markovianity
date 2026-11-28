"""Regenerate all seven figure panels and numerical diagnostics."""
import argparse,subprocess,sys,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def run(name,*args): subprocess.run([sys.executable,str(ROOT/name),*args],cwd=ROOT,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--full',action='store_true'); a=p.parse_args()
    (ROOT/'figures').mkdir(exist_ok=True)
    run('validate.py',*(['--full'] if a.full else []))
    run('certify_pivots.py',*(['--all'] if a.full else []))
    if a.full: run('moderate.py'); run('resolution_scan.py')
    run('plot_protocol.py'); run('plot_results.py'); run('plot_half_resolution.py'); run('blp_witness.py'); run('clock_mismatch.py'); run('plot_dissipation.py')
    shutil.copyfile(ROOT/'data/three_qubit_blp_prl.pdf',ROOT/'figures/figure_collective_activation.pdf')
    print('Seven figure panels regenerated in figures/.')
