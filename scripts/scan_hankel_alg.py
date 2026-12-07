#!/usr/bin/env python3
# Random scan of window configurations for hankel_alg (k, N fixed): maximize w = eps/lM.
import random, subprocess, sys
k=int(sys.argv[1]); N=int(sys.argv[2]); trials=int(sys.argv[3]); seed=int(sys.argv[4])
random.seed(seed)
print(f"# scan k={k} N={N} trials={trials} seed={seed}", flush=True)
for t in range(trials):
    r=random.choice([1,2,3,4,4,5,6])
    m=sorted(random.randint(0,N//2) for _ in range(r))
    rho=N-max(m)
    h=random.randint(max(2,rho//3), rho+2)
    args=["./hankel_alg","frac",str(k),str(N),f"{h}/{N}"]+[f"{x}/{N}" for x in m]
    try:
        out=subprocess.run(args,capture_output=True,text=True,timeout=300).stdout
    except subprocess.TimeoutExpired:
        print(f"TIMEOUT h={h} m={m}",flush=True); continue
    rows=[l for l in out.splitlines() if l.strip() and not l.startswith('#') and not l.strip().startswith('N ')]
    print(f"h={h} m={','.join(map(str,m))} | "+(rows[-1].strip() if rows else "NOROW "+out[-200:].replace('\n',' ')),flush=True)
