"""Independent numerical checks of the manuscript's archived tables.
Run with --full to recompute all 48 detection thresholds at two precisions.
The high-precision checks are not rigorous interval certificates.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
import resetting as q
ROOT=Path(__file__).resolve().parent

def main(full=False):
    rows=list(csv.DictReader((ROOT/'data/detection_thresholds.csv').open()))
    if not full: rows=[x for x in rows if float(x['log10_inverse_rt']) in (1,24)]
    checks=[]
    for row in rows:
        h=float(row['h']); log=float(row['log10_inverse_rt']); expect=int(row['N_star']); eta=str(10**(-log))
        result=[]
        for prec in (85,115):
            n,piv=q.detecting_size(eta,h,expect+1,prec); result.append(n)
        checks.append(dict(h=h,log10_inverse_rt=log,expected=expect,computed=result))
        assert result==[expect,expect],checks[-1]
    moderate=[]
    for eta in [.1,.2,.3]:
        n,_=q.detecting_size(eta,2,10); _,R=q.harmonics(eta,2,8)
        rates=[q.rhp_over_r(R[:j+1]) for j in range(1,9)]
        assert n==[3,3,2][[.1,.2,.3].index(eta)]
        assert np.all(np.diff(rates)>=-1e-12)
        moderate.append(dict(eta=eta,Nstar=n,rate=rates[n-1]))
    quantiles=[1/(2*q.quantile(2.5,z)) for z in [.25,.5,.9]]
    assert np.allclose(quantiles,[.535,.688,1.656],atol=.001)
    report=dict(threshold_checks=checks,moderate=moderate,quantile_coefficients=quantiles,shot_budget=q.shot_budget(.2,2,3),scope='Numerical agreement at two precisions; not interval enclosures.')
    (ROOT/'data/recomputed_validation.json').write_text(json.dumps(report,indent=2)); print(f'Passed {len(checks)} threshold comparisons at two precisions.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');main(p.parse_args().full)
