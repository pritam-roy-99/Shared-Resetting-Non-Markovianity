"""Regenerate six figure panels and numerical diagnostics.
--full additionally recomputes 2048-mode resolution data and all threshold signs.
"""
import argparse,subprocess,sys,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def run(name,*args): subprocess.run([sys.executable,str(ROOT/name),*args],cwd=ROOT,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--full',action='store_true'); a=p.parse_args()
    (ROOT/'figures').mkdir(exist_ok=True)
    run('validate.py',*(['--full'] if a.full else []))
    if a.full: run('moderate.py')
    run('plot_protocol.py'); run('plot_results.py'); run('blp_witness.py'); run('plot_dissipation.py')
    shutil.copyfile(ROOT/'data/three_qubit_blp_prl.pdf',ROOT/'figures/figure_collective_activation.pdf')
    print('All six figure panels regenerated in figures/.')
