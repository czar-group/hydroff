"""Direct Cartesian-wave-function references for eleven operator overlaps.

No hydroff source imports. Run with -B. All writes stay beside this script.
"""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True
import argparse
import datetime
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import platform
import time

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
import mpmath as mp  # edited by Claude, 2026-11-09: no longer adds a development .venv to sys.path

# Explicitly authorized reuse of my earlier independent integration helpers.
PRIOR = HERE.parent / 'independent_codex/reference.py'
spec = importlib.util.spec_from_file_location('codex_prior_reference', PRIOR)
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)

CASES = [
    ('o1', (1,0,0), (1,0,0), '1.31', '0.7', '0.9', '0.4'),
    ('o2', (2,1,1), (1,0,0), '1.31', '2.5', '1.1', '0.3'),
    ('o3', (2,1,0), (2,1,1), '1.31', '0.7', '0.9', '0.4'),
    ('o4', (3,2,1), (2,1,0), '0.5', '1.5', '2.1', '-0.3'),
    ('o5', (3,1,-1), (3,2,1), '1.31', '0.4', '0.5', '1.2'),
    ('o6', (4,3,2), (3,2,2), '2', '1', '0', '0'),
    ('o7', (2,0,0), (3,1,-1), '0.8', '2.5', '1.3', '2.0'),
    ('o8', (4,2,0), (4,0,0), '1.31', '3', '0.7', '0'),
    ('o9', (3,2,-2), (4,3,1), '1.2', '0.9', '1.0', '0.25'),
    ('o10', (5,4,3), (1,0,0), '1.31', '16.72', '0.8', '0.6'),
    ('o11', (3,1,1), (2,1,-1), '0.7', '0', '0', '0'),
    ('o12', (4,3,-3), (4,3,-3), '1', '0.66', '1.4', '-0.7'),
]
SETTINGS = [(24,50), (48,80), (72,110)]
NAMES = ['F'] + [f'G_{side}_{axis}' for side in ('init','final')
                 for axis in 'xyz'] + ['W_m1','W_2','T_init','T_final']


class Gaussian:
    """Exact Gaussian rational for Cartesian polynomial preprocessing."""
    def __init__(self, re=0, im=0):
        if isinstance(re, Gaussian):
            self.re, self.im = re.re, re.im
        else:
            self.re, self.im = Fraction(re), Fraction(im)
    def __add__(self, other):
        other = Gaussian(other)
        return Gaussian(self.re+other.re, self.im+other.im)
    __radd__ = __add__
    def __mul__(self, other):
        other = Gaussian(other)
        return Gaussian(self.re*other.re-self.im*other.im,
                        self.re*other.im+self.im*other.re)
    __rmul__ = __mul__
    def __neg__(self):
        return Gaussian(-self.re,-self.im)
    def __eq__(self, other):
        other = Gaussian(other)
        return self.re==other.re and self.im==other.im
    def conjugate(self):
        return Gaussian(self.re,-self.im)
    def mp(self):
        return mp.mpc(mp.mpf(self.re.numerator)/self.re.denominator,
                      mp.mpf(self.im.numerator)/self.im.denominator)
    def key(self):
        return (str(self.re),str(self.im))


def conjugate(poly):
    return {k:Gaussian(v).conjugate() for k,v in poly.items()}


def polynomial_derivative(poly, axis):
    out = {}
    for key,value in poly.items():
        if key[axis]:
            new = list(key)
            new[axis] -= 1
            out[tuple(new)] = Gaussian(value)*key[axis]
    return out


def solid_polynomial(l,m):
    """Unnormalized r^l Y_lm from Rodrigues; exact Gaussian rationals."""
    h = abs(m)
    xy = prior.poly_pow({(1,0,0):Gaussian(1),(0,1,0):Gaussian(0,1)},h)
    rr = {(2,0,0):Gaussian(1),(0,2,0):Gaussian(1),(0,0,2):Gaussian(1)}
    out = {}
    for k in range((l-h)//2+1):
        c = Fraction((-1)**(h+k)*math.factorial(2*l-2*k),
                     2**l*math.factorial(k)*math.factorial(l-k)
                     *math.factorial(l-2*k-h))
        terms = prior.poly_mul(xy,prior.poly_pow(rr,k))
        for (x,y,z),v in terms.items():
            prior.poly_add_term(out,(x,y,z+l-h-2*k),Gaussian(v)*c)
    if m < 0:
        out = {k:v.conjugate()*((-1)**h) for k,v in out.items()}
    return {k:Gaussian(v) for k,v in out.items() if v!=0}


def harmonic_normalization(l,m):
    h=abs(m)
    return mp.sqrt(mp.mpf(2*l+1)/(4*mp.pi)
                   *mp.factorial(l-h)/mp.factorial(l+h))


def radial_derivative(p, lam):
    """Coefficients of exp(+lam*r) d[exp(-lam*r) P]/dr."""
    return [(j+1)*p[j+1]-lam*p[j] if j+1<len(p) else -lam*p[j]
            for j in range(len(p))]


def convolution(a,b):
    out=[mp.mpf(0)]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            out[j+k]+=x*y
    return out


def azimuth_polynomial(poly,theta,phi):
    """Rotate q to Z, then integrate the polynomial over azimuth exactly."""
    ct,st,cp,sp=mp.cos(theta),mp.sin(theta),mp.cos(phi),mp.sin(phi)
    sub=[{(1,0,0):ct*cp,(0,1,0):-sp,(0,0,1):st*cp},
         {(1,0,0):ct*sp,(0,1,0):cp,(0,0,1):st*sp},
         {(1,0,0):-st,(0,0,1):ct}]
    degree=max((sum(key) for key in poly),default=0)
    powers=[[prior.poly_pow(s,j) for j in range(degree+1)] for s in sub]
    rotated={}
    for (a,b,c),v in poly.items():
        terms=prior.poly_mul(prior.poly_mul(powers[0][a],powers[1][b]),powers[2][c])
        for key,w in terms.items():
            prior.poly_add_term(rotated,key,Gaussian(v).mp()*w)
    out=[mp.mpc(0)]*(degree+1)
    for (a,b,c),v in rotated.items():
        if a%2 or b%2:
            continue
        h,j=a//2,b//2
        moment=(2*mp.pi*mp.factorial(2*h)*mp.factorial(2*j)
                /(4**(h+j)*mp.factorial(h)*mp.factorial(j)*mp.factorial(h+j)))
        for t in range(h+j+1):
            out[c+2*t]+=v*moment*(-1)**t*math.comb(h+j,t)
    return degree,out


def build_integrands(case):
    _,s1,s2,rhos,qs,ths,phs=case
    rho,q,theta,phi=map(mp.mpf,(rhos,qs,ths,phs))
    n1,l1,m1=s1; n2,l2,m2=s2
    h1,h2=solid_polynomial(l1,m1),solid_polynomial(l2,m2)
    hc2=conjugate(h2)
    common=prior.poly_mul(hc2,h1)
    a1,p1,d1=prior.radial_data(n1,l1,mp.mpf(1))
    a2,p2,d2=prior.radial_data(n2,l2,rho)
    normalization=a1*a2*harmonic_normalization(l1,m1)*harmonic_normalization(l2,m2)
    dp1,dp2=radial_derivative(p1,d1),radial_derivative(p2,d2)
    ddp1,ddp2=radial_derivative(dp1,d1),radial_derivative(dp2,d2)
    pp=convolution(p1,p2)
    # Terms: (exact Cartesian polynomial, radial polynomial, extra r power,
    #         exact Gaussian factor). No Schrodinger reduction is used.
    terms={name:[] for name in NAMES}
    terms['F']=[(common,pp,0,Gaussian(1))]
    terms['W_m1']=[(common,pp,-1,Gaussian(1))]
    terms['W_2']=[(common,pp,2,Gaussian(1))]
    for j,axis in enumerate('xyz'):
        unit=[0,0,0]; unit[j]=1
        radial_vector=prior.poly_mul(common,{tuple(unit):Gaussian(1)})
        terms['G_init_'+axis]=[
            (prior.poly_mul(hc2,polynomial_derivative(h1,j)),pp,0,Gaussian(0,-1)),
            (radial_vector,convolution(dp1,p2),-1,Gaussian(0,-1))]
        terms['G_final_'+axis]=[
            (prior.poly_mul(polynomial_derivative(hc2,j),h1),pp,0,Gaussian(0,1)),
            (radial_vector,convolution(p1,dp2),-1,Gaussian(0,1))]
    # Laplacian[H_lm f(r)] = H_lm [f''+2(l+1)f'/r].
    terms['T_init']=[(common,convolution(ddp1,p2),0,Gaussian(-1)),
                     (common,convolution(dp1,p2),-1,Gaussian(-2*(l1+1)))]
    terms['T_final']=[(common,convolution(p1,ddp2),0,Gaussian(-1)),
                      (common,convolution(p1,dp2),-1,Gaussian(-2*(l2+1)))]
    return terms,normalization,d1+d2,q,theta,phi


def symmetry_zeros(case,terms):
    """Prove component zeros from reflections and inversion before quadrature."""
    if mp.mpf(case[4])==0 and abs(case[1][2]-case[2][2])>1:
        return {name:(True,True,'q=0: magnetic difference exceeds scalar/vector rank')
                for name in NAMES}
    theta,phi=map(mp.mpf,case[5:])
    zero_axes=[theta==0 or (phi==0 and False), theta==0 or phi==0, False]
    out={}
    for name,parts in terms.items():
        possible=[False,False]
        for poly,radial,extra,factor in parts:
            if not any(radial):
                continue
            for powers,c in poly.items():
                if any(zero_axes[j] and powers[j]%2 for j in range(3)):
                    continue
                # The Fourier transform of a real degree-D homogeneous
                # polynomial times a real radial function has phase i**D.
                phase=[Gaussian(1),Gaussian(0,1),Gaussian(-1),Gaussian(0,-1)][sum(powers)%4]
                value=Gaussian(c)*factor*phase
                possible[0] |= bool(value.re)
                possible[1] |= bool(value.im)
        out[name]=(not possible[0],not possible[1],
                   'Cartesian reflection and homogeneous-polynomial Fourier parity')
    return out


def evaluate(case,order,dps):
    with mp.workdps(dps):
        terms,norm,delta,q,theta,phi=build_integrands(case)
        zeros=symmetry_zeros(case,terms)
        angular_cache={}
        compiled={}
        maxpower=0
        for name,parts in terms.items():
            compiled[name]=[]
            for poly,radial,extra,factor in parts:
                if not poly:
                    continue
                poly={key:Gaussian(v)*factor for key,v in poly.items() if v!=0}
                key=tuple((powers,v.key()) for powers,v in sorted(poly.items()))
                if key not in angular_cache:
                    angular_cache[key]=azimuth_polynomial(poly,theta,phi)
                degree,angular=angular_cache[key]
                rp=[]
                for j,c in enumerate(radial):
                    if c:
                        exponent=degree+extra+j+3
                        if exponent<=0:
                            raise ArithmeticError('Nonintegrable radial term')
                        rp.append((exponent,c*mp.factorial(exponent-1)))
                        maxpower=max(maxpower,exponent)
                compiled[name].append((degree,angular,rp))
        edge=min(mp.mpf(1),delta/q) if q else mp.mpf(1)
        bounds=[mp.mpf(0),edge]
        while bounds[-1]<1:
            bounds.append(min(mp.mpf(1),2*bounds[-1]))
        contributions={name:[] for name in NAMES}
        scales={name:[] for name in NAMES}
        nodes=prior.gl_nodes(order,dps)
        for lo,hi in zip(bounds,bounds[1:]):
            mid,half=(lo+hi)/2,(hi-lo)/2
            for x,w in nodes:
                u=mid+half*x
                inv=1/(delta-mp.j*q*u)
                ip=[mp.mpc(1)]
                for _ in range(maxpower):
                    ip.append(ip[-1]*inv)
                angular_values={}
                for name,parts in compiled.items():
                    values=[]; absvalues=[]
                    for degree,angular,rp in parts:
                        ak=tuple(angular)
                        if ak not in angular_values:
                            av=mp.polyval(list(reversed(angular)),u)
                            avabs=mp.fsum(abs(c)*u**j for j,c in enumerate(angular))
                            angular_values[ak]=(av,avabs)
                        av,avabs=angular_values[ak]
                        rr=[c*ip[p] for p,c in rp]
                        rv=mp.fsum(rr)
                        paired=2*mp.j*mp.im(rv) if degree%2 else 2*mp.re(rv)
                        values.append(av*paired)
                        absvalues.append(2*avabs*mp.fsum(abs(v) for v in rr))
                    contributions[name].append(half*w*mp.fsum(values))
                    scales[name].append(half*w*mp.fsum(absvalues))
        result={name:norm*mp.fsum(contributions[name]) for name in NAMES}
        absolute_scales={name:abs(norm)*mp.fsum(scales[name]) for name in NAMES}
        return result,{name:absolute_scales[name]*mp.power(10,-dps+12) for name in NAMES}, {
            'order':order,'dps':dps,'panels':len(bounds)-1,'nodes':order*(len(bounds)-1),
            'absolute_term_scales':{name:mp.nstr(v,25) for name,v in absolute_scales.items()},
            'symmetry_zeros':zeros}


def evaluate_wavefunction(state,eta,xyz):
    n,l,m=state
    r=mp.sqrt(mp.fsum(x*x for x in xyz))
    h=solid_polynomial(l,m)
    hh=mp.fsum(v.mp()*mp.fprod(x**p for x,p in zip(xyz,key)) for key,v in h.items())
    const,poly,lam=prior.radial_data(n,l,eta)
    return const*harmonic_normalization(l,m)*hh*mp.exp(-lam*r)*mp.polyval(list(reversed(poly)),r)


def self_checks():
    """Numerical differentiation of explicit wave functions; no field equations."""
    out=[]
    with mp.workdps(75):
        xyz=list(map(mp.mpf,('0.37','-0.29','0.61')))
        for state,eta in [((1,0,0),mp.mpf('1.31')),((2,1,1),mp.mpf(1)),
                          ((3,2,-2),mp.mpf('1.2')),((4,1,0),mp.mpf('0.7')),
                          ((5,4,3),mp.mpf(1))]:
            n,l,m=state; r=mp.sqrt(mp.fsum(x*x for x in xyz))
            h=solid_polynomial(l,m)
            hv=mp.fsum(v.mp()*mp.fprod(x**p for x,p in zip(xyz,key)) for key,v in h.items())
            const,p,lam=prior.radial_data(n,l,eta)
            dp=radial_derivative(p,lam); ddp=radial_derivative(dp,lam)
            pv=mp.polyval(list(reversed(p)),r)
            dpv=mp.polyval(list(reversed(dp)),r)
            ddpv=mp.polyval(list(reversed(ddp)),r)
            pref=const*harmonic_normalization(l,m)*mp.exp(-lam*r)
            errors=[]
            lap_num=mp.mpc(0)
            for j in range(3):
                def at(t):
                    point=xyz.copy(); point[j]=t
                    return evaluate_wavefunction(state,eta,point)
                dh=polynomial_derivative(h,j)
                dhv=mp.fsum(v.mp()*mp.fprod(x**p for x,p in zip(xyz,key)) for key,v in dh.items())
                analytic=pref*(pv*dhv+hv*dpv*xyz[j]/r)
                errors.append(abs(mp.diff(at,xyz[j])-analytic))
                lap_num+=mp.diff(at,xyz[j],2)
            lap_analytic=pref*hv*(ddpv+2*(l+1)*dpv/r)
            errors.append(abs(lap_num-lap_analytic))
            discrepancy=max(errors)
            if discrepancy>mp.mpf('1e-65'):
                raise ArithmeticError('Cartesian differentiation check failed')
            out.append({'state':state,'radius':str(eta),
                        'max_absolute_derivative_discrepancy':mp.nstr(discrepancy,12),
                        'passed':True})
        # Explicit known normalization/phase checks for 1s and 2p+1.
        r=mp.sqrt(mp.fsum(x*x for x in xyz)); x,y,z=xyz
        known=[((1,0,0),mp.exp(-r)/mp.sqrt(mp.pi)),
               ((2,1,1),-(x+mp.j*y)*mp.exp(-r/2)/(8*mp.sqrt(mp.pi)))]
        for state,value in known:
            discrepancy=abs(evaluate_wavefunction(state,mp.mpf(1),xyz)-value)
            if discrepancy>mp.mpf('1e-65'):
                raise ArithmeticError('Explicit CS wave-function check failed')
            out.append({'state':state,'explicit_wavefunction_discrepancy':mp.nstr(discrepancy,12),'passed':True})
    return out


def serialize_runs(runs):
    with mp.workdps(150):
        result={}; passed=True
        for name in NAMES:
            z=runs[-1][0][name]
            flags=runs[-1][2]['symmetry_zeros'][name]
            record={'error_is_rigorous':False,'error_kind':'estimated','error_estimate':{}}
            for j,(part,label) in enumerate([(mp.re,'re'),(mp.im,'im')]):
                exact_zero=flags[j]
                printed='0' if exact_zero else mp.nstr(part(z),21)
                d01=abs(part(runs[-2][0][name]-runs[-3][0][name]))
                d12=abs(part(runs[-1][0][name]-runs[-2][0][name]))
                quad=10*max(d01,d12)
                rounding=max(run[1][name] for run in runs[-3:])
                serialization=abs(mp.mpf(printed)-part(z))
                estimate=mp.mpf(0) if exact_zero else quad+rounding+serialization
                if exact_zero:
                    ok=abs(part(z))<=max(rounding,quad,mp.mpf('1e-60'))
                else:
                    ok=bool(part(z) and estimate<=abs(part(z))*mp.mpf('1e-12'))
                passed &= bool(ok)
                record[label]=printed
                record['error_estimate'][label]={
                    'absolute_estimate':mp.nstr(estimate,12),
                    'relative_estimate':None if exact_zero or not part(z) else mp.nstr(estimate/abs(part(z)),12),
                    'quadrature_precision_differences':[mp.nstr(d01,12),mp.nstr(d12,12)],
                    'roundoff_indicator':mp.nstr(rounding,12),
                    'serialization_difference':mp.nstr(serialization,12),
                    'exact_zero_by_symmetry':bool(exact_zero),
                    'symmetry_reason':flags[2] if exact_zero else None,
                    'raw_component_residual':mp.nstr(part(z),12) if exact_zero else None,
                    'meets_12_significant_digits_estimate':bool(ok)}
            result[name]=record
        return result,bool(passed)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results.json')
    parser.add_argument('--cases',nargs='*',help='Optional subset for a pilot run')
    args=parser.parse_args()
    output=(HERE/args.output).resolve()
    if output.parent!=HERE or output.exists():
        parser.error('Choose a new JSON filename in the authorized directory')
    started,cpu=time.perf_counter(),time.process_time()
    doc={'schema_version':1,
         'method':'Explicit Cartesian hydrogenic wave functions and derivatives; analytic radial Laplace and azimuth integrals; composite Gauss-Legendre polar quadrature',
         'independence':'No hydroff import or source read for this reference computation. No Schrodinger equation, Rayleigh expansion, 3j symbols, vector harmonics, or hypergeometric formula.',
         'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'conventions':{'a1':'1','a2':'rho','fourier_sign':'+i q dot r',
                        'harmonics':'orthonormal Condon-Shortley; radial functions positive near origin',
                        'p':'-i grad, in hbar/a1','angles':'radians; exact decimal strings'},
         'environment':{'python':sys.version,'executable':sys.executable,'platform':platform.platform(),
                        'mpmath_version':mp.__version__,'mpmath_module':mp.__file__,
                        'processes':1,'additional_workers':0,'threads_per_process':1},
         'source_sha256':{str(p.relative_to(PROJECT)):hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in (Path(__file__),PRIOR)},
         'settings':[{'order':n,'dps':d} for n,d in SETTINGS],
         'error_is_rigorous':False,'self_checks':self_checks(),'results':[]}
    for case in CASES:
        if args.cases and case[0] not in args.cases:
            continue
        began=time.perf_counter()
        record={'id':case[0],'inputs':{'initial':case[1],'final':case[2],
                 'rho':case[3],'q':case[4],'theta_q':case[5],'phi_q':case[6]}}
        try:
            runs=[]
            for order,dps in SETTINGS:
                stamp=time.perf_counter()
                values,rnd,meta=evaluate(case,order,dps)
                meta['wall_seconds']=time.perf_counter()-stamp
                with mp.workdps(150):
                    meta['values']={name:{'re':mp.nstr(mp.re(z),45),'im':mp.nstr(mp.im(z),45)}
                                    for name,z in values.items()}
                runs.append((values,rnd,meta))
            quantities,passed=serialize_runs(runs)
            if not passed:
                values,rnd,meta=evaluate(case,96,140)
                with mp.workdps(150):
                    meta['values']={name:{'re':mp.nstr(mp.re(z),45),'im':mp.nstr(mp.im(z),45)}
                                    for name,z in values.items()}
                runs.append((values,rnd,meta))
                quantities,passed=serialize_runs(runs)
            record.update({'quantities':quantities,'runs':[r[2] for r in runs],
                           'status':'passed_estimated_12_digits' if passed else 'accuracy_not_established'})
        except Exception as exc:
            record.update({'status':'failed','error':type(exc).__name__+': '+str(exc)})
        record['wall_seconds']=time.perf_counter()-began
        doc['results'].append(record)
        doc['runtime']={'wall_seconds':time.perf_counter()-started,
                        'cpu_seconds':time.process_time()-cpu,
                        'peak_process_memory_bytes':prior.peak_memory_bytes()}
        output.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf-8')
        print(case[0],record['status'],f"{record['wall_seconds']:.3f}s",record.get('error',''),flush=True)
    doc['completed_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    doc['runtime']={'wall_seconds':time.perf_counter()-started,'cpu_seconds':time.process_time()-cpu,
                    'peak_process_memory_bytes':prior.peak_memory_bytes()}
    output.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf-8')
    print('OUTPUT',output,'RUNTIME',doc['runtime'],flush=True)


if __name__=='__main__':
    main()
