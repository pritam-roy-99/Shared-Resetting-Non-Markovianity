"""Outward-rounded interval evaluation of Kummer modes and Hermitian LDL signs.
Taylor remainder is enclosed in a complex rectangle.
"""
import mpmath as mp
import json, math
from pathlib import Path
DATA=Path(__file__).resolve().parent/"data"
iv=mp.iv
iv.dps=150

def kummer(a,b,z,Q,K=None):
    if K is None: K=max(220,6*Q+100)
    term=iv.mpc(1); v=term
    for k in range(1,K+1):
        term=term*(a+k-1)*z/((b+k-1)*k);v+=term
    bound=iv.mpf(Q)**(K+1)/math.factorial(K+1)/(1-iv.mpf(Q)/(K+2))
    d=iv.mpf([-1,1])*bound
    return v+iv.mpc(d,d)

def check(eta,h,N):
    e=iv.mpf(eta); hh=iv.mpf(h); R=[iv.mpc(1)]; G=[iv.mpc(1)]
    for j in range(1,N+1):
        s=iv.mpc(0,j*hh); z=-(e+s); a=s/(e+s); Q=math.ceil(float(abs(z).b))+1
        f=kummer(a,1,z,Q);fp=-s*kummer(a+1,2,z,Q)
        assert abs(f).a>0
        G.append(f);R.append(1+(fp/f+s)/e)
    conj=lambda v:iv.mpc(v.real,-v.imag)
    f=lambda j:R[j] if j>=0 else conj(R[-j])
    L=[[iv.mpc(0) for _ in range(N)] for _ in range(N)];d=[]
    for a in range(N):
        for b in range(a):
            L[a][b]=(2*f(b-a)-f(b-a-1)-f(b-a+1)-sum((L[a][k]*d[k]*conj(L[b][k]) for k in range(b)),iv.mpc(0)))/d[b]
        p=(2*f(0)-f(-1)-f(1)-sum((L[a][k]*d[k]*conj(L[a][k]) for k in range(a)),iv.mpc(0))).real
        d.append(p);L[a][a]=iv.mpc(1)
        if p.b<0:break
        assert p.a>0
    assert len(d)==N and d[-1].b<0
    return {'eta':eta,'h':h,'N':N,'pivots':[[math.nextafter(float(p.a),-math.inf),math.nextafter(float(p.b),math.inf)] for p in d], 'min_abs_G_lower':min(math.nextafter(float(abs(g).a),-math.inf) for g in G)}
if __name__=='__main__':
    rows=[check(e,h,n) for e,h,n in [('2','5',3),('.1','2',3),('.2','2',3),('.3','2',2)]]
    print(json.dumps(rows,indent=2));(DATA/'pivot_intervals.json').write_text(json.dumps(rows,indent=2))
    import argparse,csv
    parser=argparse.ArgumentParser();parser.add_argument('--all',action='store_true');args=parser.parse_args()
    if args.all:
        records=[]
        for row in csv.DictReader((DATA/'detection_thresholds.csv').open()):
            lg=float(row['log10_inverse_rt']); e='0.03' if abs(lg-1.52287874528)<1e-9 else '0.003' if abs(lg-2.52287874528)<1e-9 else '1e-'+str(int(lg))
            rec=check(e,row['h'],int(row['N_star']));records.append(rec);print(e,row['h'],rec['N'],flush=True)
        (DATA/'threshold_intervals.json').write_text(json.dumps(records,indent=2))
