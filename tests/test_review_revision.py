"""Regression checks for the stronger demonstration and resolution plot."""
from pathlib import Path
import csv
import numpy as np
from certify_pivots import check
from resolution_scan import scan
ROOT=Path(__file__).resolve().parents[1]
def test_strong_and_moderate_threshold_intervals():
    for eta,h,N in [('2','5',3),('.1','2',3),('.2','2',3),('.3','2',2)]:
        r=check(eta,h,N)
        assert r['min_abs_G_lower']>0
        assert all(a>0 for a,b in r['pivots'][:-1]) and r['pivots'][-1][1]<0

def test_half_resolution_crossings():
    for eta,expected in [(1e-3,33),(1e-5,53),(1e-9,93)]:
        v=scan(eta,dps=85,driver='evd')
        assert v['N_half_leading']==expected
        assert v['N_lower']<=expected<=v['N_upper']
        assert v['g_previous']<eta/4<=v['g_over_r_at_N']
        if eta<=1e-5: assert v['N_lower']==v['N_upper']==expected

def test_clock_mismatch_data():
    rows=list(csv.DictReader((ROOT/'data/clock_mismatch.csv').open()))
    r=next(v for v in rows if float(v['gamma_over_r'])==.01)
    assert np.isclose(float(r['finite_step_min_eig']),-.01496631316448,atol=1e-10)
    assert np.isclose(float(r['fixed_pair_gain']),.00261480110982,atol=1e-10)
