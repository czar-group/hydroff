"""Independent Eq. (3.1) references. No hydroff imports or source dependencies.

Run with -B. Only the explicitly selected JSON output in this directory is written.
"""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True
import argparse
import ctypes
import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import time
from fractions import Fraction

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
import mpmath as mp  # edited by Claude, 2026-11-09: no longer adds a development .venv to sys.path

CASES = [
    ('c1', (2,1,0), (2,1,1), '1.31', '0.7', '0.9', '0.4'),
    ('c2', (3,2,1), (2,1,0), '0.5', '1.5', '2.1', '-0.3'),
    ('c3', (3,1,-1), (3,2,1), '1.31', '0.4', '0.5', '1.2'),
    ('c4', (4,3,2), (3,2,2), '2', '1', '0', '0'),
    ('c5', (2,0,0), (3,1,-1), '0.8', '2.5', '1.3', '2.0'),
    ('c6', (4,2,0), (4,0,0), '1.31', '3', '0.7', '0'),
    ('c7', (3,2,-2), (4,3,1), '1.2', '0.9', '1.0', '0.25'),
    ('c8', (4,1,1), (2,1,-1), '0.7', '1.1', '2.5', '-1'),
    ('c9', (5,4,3), (5,4,3), '1', '0.66', '0', '0'),
    ('c10', (1,0,0), (2,1,1), '1.31', '15', '0.8', '0.6'),
]
SETTINGS = [(24, 45), (48, 70), (72, 90)]
_nodes = {}


def poly_add_term(p, key, value):
    p[key] = p.get(key, 0) + value


def poly_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            poly_add_term(out, tuple(x+y for x,y in zip(ka,kb)), va*vb)
    return {k:v for k,v in out.items() if v != 0}


def poly_pow(a, n):
    out = {(0,0,0): 1}
    for _ in range(n):
        out = poly_mul(out, a)
    return out


def solid_harmonic(l, m):
    """Cartesian polynomial r**l Y_lm, from Rodrigues, including CS phase.

    Coefficients before normalization are Gaussian rationals, represented as
    mpmath numbers at the current precision. No harmonic library is used.
    """
    h = abs(m)
    norm = mp.sqrt(mp.mpf(2*l+1)/(4*mp.pi)
                   * mp.factorial(l-h)/mp.factorial(l+h))
    xy = poly_pow({(1,0,0):1, (0,1,0):mp.j}, h)
    rr = {(2,0,0):1, (0,2,0):1, (0,0,2):1}
    out = {}
    for k in range((l-h)//2+1):
        a = Fraction((-1)**(h+k)*math.factorial(2*l-2*k),
                     2**l*math.factorial(k)*math.factorial(l-k)
                     *math.factorial(l-2*k-h))
        term = poly_mul(xy, poly_pow(rr, k))
        for (x,y,z), v in term.items():
            poly_add_term(out, (x,y,z+l-h-2*k),
                          v*(mp.mpf(a.numerator)/a.denominator)*norm)
    if m < 0:
        out = {k:(-1)**h*mp.conj(v) for k,v in out.items()}
    return out


def angular_polynomial(l1, m1, l2, m2, theta):
    """Azimuthal integral at phi_q=0, polynomial A(u), u=cos(theta').

    Rotate original (x,y,z) = (cos(theta)X+sin(theta)Z, Y,
    -sin(theta)X+cos(theta)Z). Integrate X^a Y^b Z^c on a unit
    latitude circle. Odd a or b integrates to zero exactly.
    """
    product = poly_mul(solid_harmonic(l1,m1),
                       {k:mp.conj(v) for k,v in solid_harmonic(l2,m2).items()})
    ct, st = mp.cos(theta), mp.sin(theta)
    substitutions = [{(1,0,0):ct,(0,0,1):st},
                     {(0,1,0):1},
                     {(1,0,0):-st,(0,0,1):ct}]
    powers = [[poly_pow(p,n) for n in range(l1+l2+1)] for p in substitutions]
    rotated = {}
    for (a,b,c), v in product.items():
        terms = poly_mul(poly_mul(powers[0][a],powers[1][b]),powers[2][c])
        for key,w in terms.items():
            poly_add_term(rotated,key,v*w)
    out = [mp.mpf(0)]*(l1+l2+1)
    for (a,b,c), v in rotated.items():
        if a%2 or b%2:
            continue
        # Surviving coefficients are real at phi_q=0 by reflection symmetry.
        if mp.im(v) != 0:
            raise ArithmeticError('Unexpected imaginary surviving angular coefficient')
        h,j = a//2,b//2
        moment = (2*mp.pi*mp.factorial(2*h)*mp.factorial(2*j)
                  /(4**(h+j)*mp.factorial(h)*mp.factorial(j)*mp.factorial(h+j)))
        for t in range(h+j+1):
            out[c+2*t] += mp.re(v)*moment*(-1)**t*math.comb(h+j,t)
    return out


def radial_data(n, l, eta):
    """R_nl = constant * r**l * exp(-r/(eta*n)) * polynomial(r)."""
    p = n-l-1
    beta = 2/(eta*n)
    const = 2/(eta**mp.mpf('1.5')*n*n)*mp.sqrt(mp.factorial(p)/mp.factorial(n+l))*beta**l
    coefs = [(-beta)**k*mp.factorial(n+l)
             /(mp.factorial(k)*mp.factorial(p-k)*mp.factorial(2*l+1+k))
             for k in range(p+1)]
    return const, coefs, 1/(eta*n)


def gl_nodes(order, dps):
    key = (order,dps)
    if key not in _nodes:
        x,w = mp.gauss_quadrature(order, 'legendre')
        _nodes[key] = list(zip(x,w))
    return _nodes[key]


def evaluate(case, order, dps):
    """Analytic radial/azimuth integrals, numerical remaining polar integral."""
    _, state1,state2,rho_s,q_s,theta_s,phi_s = case
    with mp.workdps(dps):
        rho,q,theta,phi = map(mp.mpf,(rho_s,q_s,theta_s,phi_s))
        n1,l1,m1 = state1
        n2,l2,m2 = state2
        a1, p1, d1 = radial_data(n1,l1,mp.mpf(1))
        a2, p2, d2 = radial_data(n2,l2,rho)
        delta, L = d1+d2, l1+l2
        angular = angular_polynomial(l1,m1,l2,m2,theta)
        radial = [mp.mpf(0)]*(len(p1)+len(p2)-1)
        for a,ca in enumerate(p1):
            for b,cb in enumerate(p2):
                radial[a+b] += ca*cb
        powers = [(L+k+3, c*mp.factorial(L+k+2)) for k,c in enumerate(radial)]
        # Geometric panels resolve the nearest complex poles u=+-i*delta/q.
        edge = min(mp.mpf(1),delta/q) if q else mp.mpf(1)
        bounds = [mp.mpf(0),edge]
        while bounds[-1] < 1:
            bounds.append(min(mp.mpf(1),2*bounds[-1]))
        nodes = gl_nodes(order,dps)
        contributions, absolute_terms = [], []
        for lo,hi in zip(bounds,bounds[1:]):
            mid,half = (lo+hi)/2,(hi-lo)/2
            for x,w in nodes:
                u = mid+half*x
                aa = mp.polyval(list(reversed(angular)),u)
                # An absolute-term scale retains cancellation in both polynomials.
                aa_abs = mp.fsum(abs(c)*u**k for k,c in enumerate(angular))
                denom = delta-mp.j*q*u
                terms = [c/denom**p for p,c in powers]
                value = aa*mp.fsum(terms)
                component = mp.im(value) if L%2 else mp.re(value)
                contributions.append(half*w*component)
                absolute_terms.append(half*w*aa_abs*mp.fsum(abs(t) for t in terms))
        amplitude = 2*a1*a2*mp.fsum(contributions)
        phase = (mp.j if L%2 else mp.mpf(1))*mp.exp(mp.j*(m1-m2)*phi)
        result = amplitude*phase
        scale = 2*abs(a1*a2)*mp.fsum(absolute_terms)
        indicator = scale*mp.power(10,-dps+10)
        exact_re_zero = bool(L%2 and (m1==m2 or phi==0))
        exact_im_zero = bool(not L%2 and (m1==m2 or phi==0))
        return result, indicator, {'order':order,'dps':dps,'panels':len(bounds)-1,
            'nodes':order*(len(bounds)-1),'absolute_term_scale':mp.nstr(scale,30),
            'roundoff_indicator':mp.nstr(indicator,15),
            'exact_re_zero':exact_re_zero,'exact_im_zero':exact_im_zero}


def peak_memory_bytes():
    if os.name == 'nt':
        from ctypes import wintypes
        class Counters(ctypes.Structure):
            _fields_ = [('cb',wintypes.DWORD),('PageFaultCount',wintypes.DWORD)] + [
                (name,ctypes.c_size_t) for name in ('PeakWorkingSetSize','WorkingSetSize',
                'QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage',
                'QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage')]
        c = Counters()
        c.cb = ctypes.sizeof(c)
        kernel = ctypes.WinDLL('kernel32',use_last_error=True)
        psapi = ctypes.WinDLL('psapi',use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE,ctypes.POINTER(Counters),wintypes.DWORD]
        if psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(),ctypes.byref(c),c.cb):
            return c.PeakWorkingSetSize
        return None
    import resource
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value if sys.platform == 'darwin' else value*1024


def self_checks():
    checks = [
        ('unequal_1s', (1,0,0),(1,0,0),'1.31','0.7','0.9','0.4'),
        ('phase_1s_2p', (1,0,0),(2,1,1),'1.31','15','0.8','0.6'),
        ('diagonal_2p', (2,1,0),(2,1,0),'1','0.66','0.7','0'),
    ]
    out = []
    for case in checks:
        z,_,_ = evaluate(case,48,70)
        with mp.workdps(70):
            rho,q,theta,phi = map(mp.mpf,case[3:])
            if case[0] == 'unequal_1s':
                ref = 8*rho**mp.mpf('1.5')*(1+rho)/((1+rho)**2+rho*rho*q*q)**2
            elif case[0] == 'phase_1s_2p':
                d = 1+1/(2*rho)
                ref = -4*mp.j*d*q*mp.sin(theta)*mp.exp(-mp.j*phi)/(rho**mp.mpf('2.5')*(d*d+q*q)**3)
            else:
                ref = (1+q*q-6*(q*mp.cos(theta))**2)/(1+q*q)**4
            err = abs(z-ref)
            ok = err < mp.mpf('1e-35')*max(abs(ref),mp.mpf('1e-30'))
            out.append({'id':case[0],'absolute_discrepancy':mp.nstr(err,12),'passed':bool(ok)})
            if not ok:
                raise ArithmeticError('Closed-form self check failed: '+str(out[-1]))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results.json',help='New JSON filename in this script directory')
    args = parser.parse_args()
    output = (HERE/args.output).resolve()
    if output.parent != HERE:
        parser.error('Output must be in the explicitly authorized script directory')
    if output.exists():
        parser.error('Preserving existing evidence; select a new --output filename')
    started, cpu = time.perf_counter(),time.process_time()
    doc = {'schema_version':1,'method':'Cartesian hydrogenic polynomials; analytic radial Laplace and azimuth integrals; composite Gauss-Legendre polar quadrature',
        'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'independence':'Written and all references completed before any hydroff source or tests were read. No hydroff import.',
        'conventions':{'fourier_sign':'+i q dot r','harmonics':'orthonormal Condon-Shortley','rho':'a2/a1','q':'a1*physical_momentum/hbar','angles':'radians; exact decimal inputs'},
        'environment':{'python':sys.version,'executable':sys.executable,'platform':platform.platform(),
            'mpmath_version':mp.__version__,'mpmath_module':mp.__file__,
            'processes':1,'additional_workers':0,'threads_per_process':1},
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'error_kind':'estimated, not rigorous','settings':[{'order':n,'dps':d} for n,d in SETTINGS],
        'self_checks':[],'results':[]}
    doc['self_checks'] = self_checks()
    for case in CASES:
        t = time.perf_counter()
        record = {'id':case[0],'inputs':{'initial':case[1],'final':case[2],
            'rho':case[3],'q':case[4],'theta_q':case[5],'phi_q':case[6]}}
        try:
            runs = []
            for order,dps in SETTINGS:
                rt = time.perf_counter()
                z,rnd,meta = evaluate(case,order,dps)
                meta['wall_seconds'] = time.perf_counter()-rt
                with mp.workdps(100):
                    meta['re'] = mp.nstr(mp.re(z),45)
                    meta['im'] = mp.nstr(mp.im(z),45)
                runs.append((z,rnd,meta))
            with mp.workdps(110):
                z0,z1,z2 = [r[0] for r in runs]
                re_s,im_s = mp.nstr(mp.re(z2),21),mp.nstr(mp.im(z2),21)
                errors = {}
                passed = True
                for label,part,printed in [('re',mp.re,re_s),('im',mp.im,im_s)]:
                    exact_zero = runs[-1][2]['exact_'+label+'_zero']
                    diff01,diff12 = abs(part(z1-z0)),abs(part(z2-z1))
                    # Conservative empirical estimate, including decimal serialization.
                    quadrature_est = 10*max(diff01,diff12)
                    roundoff_est = max(r[1] for r in runs)
                    serialization = abs(mp.mpf(printed)-part(z2))
                    estimate = mp.mpf(0) if exact_zero else quadrature_est+roundoff_est+serialization
                    ok = (part(z2)==0) if exact_zero else (part(z2)!=0 and estimate <= abs(part(z2))*mp.mpf('1e-12'))
                    passed = passed and bool(ok)
                    errors[label] = {'absolute_estimate':mp.nstr(estimate,12),
                        'relative_estimate':None if exact_zero else mp.nstr(estimate/abs(part(z2)),12) if part(z2) else None,
                        'difference_24_48':mp.nstr(diff01,12),'difference_48_72':mp.nstr(diff12,12),
                        'serialization_difference':mp.nstr(serialization,12),
                        'exact_zero_by_symmetry':exact_zero,'meets_12_significant_digits_estimate':bool(ok)}
                record.update({'re':re_s,'im':im_s,'error_estimate':errors,
                    'complex_absolute_error_estimate':mp.nstr(mp.sqrt(sum(mp.mpf(e['absolute_estimate'])**2 for e in errors.values())),12),
                    'error_is_rigorous':False,'status':'passed_estimated_12_digits' if passed else 'accuracy_not_established',
                    'runs':[r[2] for r in runs]})
        except Exception as exc:
            record.update({'status':'failed','error':type(exc).__name__+': '+str(exc)})
        record['wall_seconds'] = time.perf_counter()-t
        doc['results'].append(record)
        doc['runtime'] = {'wall_seconds':time.perf_counter()-started,'cpu_seconds':time.process_time()-cpu,'peak_process_memory_bytes':peak_memory_bytes()}
        output.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf-8')
        print(record['id'],record['status'],record.get('re'),record.get('im'),f"{record['wall_seconds']:.3f}s",flush=True)
    doc['completed_utc'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    doc['runtime'] = {'wall_seconds':time.perf_counter()-started,'cpu_seconds':time.process_time()-cpu,'peak_process_memory_bytes':peak_memory_bytes()}
    output.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf-8')
    print('OUTPUT',output,'RUNTIME',doc['runtime'],flush=True)


if __name__ == '__main__':
    main()
