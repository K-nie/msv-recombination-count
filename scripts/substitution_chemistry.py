#!/usr/bin/env python3
"""Physicochemical reading of the nine MSV-A diagnostic substitutions.

Properties are standard published per-residue values: Kyte-Doolittle hydropathy,
Zamyatnin side-chain volume (A^3), formal side-chain charge at pH 7, and side-chain
pKa where the group titrates. Reads results/tables/diagnostic_sites.csv and writes
results/tables/substitution_chemistry.csv.
"""
import csv

KD = dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,
          L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
VOL = dict(A=88.6,R=173.4,N=114.1,D=111.1,C=108.5,Q=143.8,E=138.4,G=60.1,H=153.2,
           I=166.7,L=166.7,K=168.6,M=162.9,F=189.9,P=112.7,S=89.0,T=116.1,W=227.8,
           Y=193.6,V=140.0)
CHG = dict(R=1,K=1,H=0.1,D=-1,E=-1)
PKA = dict(R=12.5,K=10.5,H=6.0,D=3.9,E=4.3,C=8.3,Y=10.1)
CLASS = dict(R="basic",K="basic",H="basic",D="acidic",E="acidic",N="polar",Q="polar",
             S="polar",T="polar",C="polar",Y="polar",G="small",A="small",P="small",
             V="hydrophobic",L="hydrophobic",I="hydrophobic",M="hydrophobic",
             F="aromatic",W="aromatic")

rows = list(csv.DictReader(open("results/tables/diagnostic_sites.csv")))
out = []
for r in rows:
    a, g = r["MSV_A"], r["grass"]
    out.append(dict(protein=r["protein"], site=r["site"], outgroup=g, msv_a=a,
                    change=f"{g}>{a}",
                    class_change=f"{CLASS[g]}>{CLASS[a]}",
                    d_charge=round(CHG.get(a,0)-CHG.get(g,0),2),
                    d_hydropathy=round(KD[a]-KD[g],1),
                    d_volume=round(VOL[a]-VOL[g],1),
                    pka_outgroup=PKA.get(g,""), pka_msv_a=PKA.get(a,"")))
with open("results/tables/substitution_chemistry.csv","w",newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)

hdr = f"{'site':10} {'change':8} {'class':24} {'dq':>5} {'dKD':>6} {'dV':>7}  pKa"
print(hdr); print("-"*len(hdr))
for o in out:
    print(f"{o['protein']+' '+str(o['site']):10} {o['change']:8} {o['class_change']:24} "
          f"{o['d_charge']:>5} {o['d_hydropathy']:>6} {o['d_volume']:>7}  "
          f"{o['pka_outgroup']} -> {o['pka_msv_a']}")
n_basic = sum(1 for o in out if o['class_change'].startswith('basic'))
print(f"\nsubstitutions out of a basic residue: {n_basic}/{len(out)}")
print("K>R:", sum(1 for o in out if o['change']=='K>R'), " K>other basic:",
      sum(1 for o in out if o['change'].startswith('K>') and 'basic>basic' in o['class_change']))
print("charge lost:", [o['protein']+str(o['site']) for o in out if o['d_charge']<-0.5])
