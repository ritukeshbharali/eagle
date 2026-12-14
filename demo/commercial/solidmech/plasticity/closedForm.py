#!/usr/bin/env python3
"""Closed-form reference values of the plasticity demos.

Prints the values listed in the problem.pro comments of
indeterminateBar (BISO), heatedPlate (BKIN, and BISO for comparison),
tensileHeating (MISO) and cyclicRod (MKIN). Pure Python, no packages.

Updates (when, what and who)
   - [09 December 2026] First version. (RB)
"""
import math
def lin(T,T0,T1,v0,v1):
    w=min(max((T-T0)/(T1-T0),0),1); return v0+(v1-v0)*w

# ---------- 1D bilinear (iso or kin), exact for a monotonic segment
class Bilin:
    def __init__(s,E,sy,H,kin): s.E,s.sy,s.H,s.kin=E,sy,H,kin; s.ep=0.; s.p=0.
    def go(s,eps):
        E,sy,H=s.E,s.sy,s.H
        st=E*(eps-s.ep)
        if s.kin:
            x=H*s.ep; xi=st-x
            if abs(xi)>sy:
                dg=(abs(xi)-sy)/(E+H); sg=math.copysign(1,xi); s.ep+=sg*dg; s.p+=dg; st-=E*sg*dg
        else:
            if abs(st)>sy+H*s.p:
                dg=(abs(st)-sy-H*s.p)/(E+H); sg=math.copysign(1,st); s.ep+=sg*dg; s.p+=dg; st-=E*sg*dg
        return st

def tri(t): return abs(abs(t-1)-2)-1

print("== BISO indeterminate bar ==")
T=300; E=lin(T,20,520,2e5,1.6e5); sy=lin(T,20,520,250,150); Et=lin(T,20,520,2e4,1e4); H=E*Et/(E-Et)
print("E sy Et H",E,sy,Et,H)
L=Bilin(E,sy,H,False); R=Bilin(E,sy,H,False)
# turning points at t=1,3; evaluate path: go through turning points in order
path=[0.5,1,2,3,4]; prev=0
for t in path:
    # pass turning points between prev and t
    for tp in [1,3]:
        if prev<tp<t: d=0.006*tri(tp); L.go(d); R.go(-d/2)
    d=0.006*tri(t); s1=L.go(d); s2=R.go(-d/2); prev=t
    print("%.1f %8.4f %14.7f %14.7f %14.7f"%(t,d,s1,s2,s1-s2))

print("== BKIN heated plate ==")
E=2e5; nu=0.3; a=1.2e-5; sy=250; Et=2e3; H=E*Et/(E-Et); Es=E/(2*(1-nu))
print("H Es",H,Es)
P=Bilin(Es,sy,H,True)
def Tt(t): return 20+400*(t if t<=1 else 2-t)
prev=0
for t in [0.25,0.5,1.0,1.25,1.5,1.75,2.0]:
    if prev<1<t: P.go(-2*a*400)
    dT=Tt(t)-20; s=P.go(-2*a*dT); prev=t
    kap=P.ep; ezz=-2*nu*s/E+a*dT-kap
    print("%.2f T=%5.0f sigma=%14.7f eps_zz=%.9e"%(t,Tt(t),s,ezz))

print("== MISO tension + heating ==")
c0=([0,0.002,0.01,0.05],[250,280,320,360]); c1=([0,0.004,0.02],[180,200,215])
def cur(c,p):
    x,y=c
    if p>=x[-1]: return y[-1],0.0
    for i in range(len(x)-1):
        if p<x[i+1]: k=(y[i+1]-y[i])/(x[i+1]-x[i]); return y[i]+k*(p-x[i]),k
def sY(p,T):
    w=min(max((T-20)/380,0),1); a,ka=cur(c0,p); b,kb=cur(c1,p); return (1-w)*a+w*b,(1-w)*ka+w*kb
def Ef(T): return lin(T,20,400,2e5,1.7e5)
def solve(eps,T,p0):
    E=Ef(T)
    if E*(eps-p0)<=sY(p0,T)[0]: return p0,E*(eps-p0)
    # bisection on p>=p0 of E(eps-p)-sY(p,T)=0
    lo,hi=p0,eps
    for _ in range(200):
        m=0.5*(lo+hi)
        if E*(eps-m)-sY(m,T)[0]>0: lo=m
        else: hi=m
    return lo,E*(eps-lo)
def epsT(t):
    e=0.01*min(t,1)+0.01*max(t-2,0); T=20 if t<=1 else min(20+380*(t-1),400); return e,T
p=0
for t in [0.5,1.0,1.25,1.5,2.0,2.5,3.0]:
    e,T=epsT(t); p,s=solve(e,T,p)
    print("%.2f eps=%.4f T=%5.1f p=%.9f sigma=%.7f"%(t,e,T,p,s))

print("== MKIN cyclic rod, T=210 ==")
e=[0.00125,0.005,0.02]; s=[250,300,340]; e1=[0.0009,0.005,0.02]; s1=[180,220,250]
E=2e5; w=(210-20)/380
pp=[(1-w)*(e[i]-s[i]/E)+w*(e1[i]-s1[i]/E) for i in range(3)]; ss=[(1-w)*s[i]+w*s1[i] for i in range(3)]
ee=[pp[i]+ss[i]/E for i in range(3)]; print("curve",ee,ss)
def f(x):
    sg=math.copysign(1,x); x=abs(x)
    if x<=ee[0]: return sg*E*x
    for i in range(2):
        if x<=ee[i+1]: return sg*(ss[i]+(ss[i+1]-ss[i])/(ee[i+1]-ee[i])*(x-ee[i]))
    return sg*ss[-1]
A=0.01
def mk(t):
    eps=A*tri(t)
    if t<=1: return eps,f(eps)
    if t<=3: return eps, f(A)-2*f((A-eps)/2)
    return eps, -f(A)+2*f((eps+A)/2)
for t in [0.5,1,1.5,2,2.5,3,4,5]:
    eps,sg=mk(t); print("%.1f eps=%8.5f sigma=%14.7f F=pi*sigma=%14.7f"%(t,eps,sg,math.pi*sg))

print("== heatedPlate with BISO: residual stress at T = 20 ==")
E=2e5; nu=0.3; a=1.2e-5; sy=250; Et=2e3; H=E*Et/(E-Et); Es=E/(2*(1-nu))
P=Bilin(Es,sy,H,False); P.go(-2*a*400); print("%.7f"%P.go(0.0))
