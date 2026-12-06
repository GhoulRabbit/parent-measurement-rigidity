"""Finite tests for the parent-measurement formulas; requires NumPy and SciPy."""
from fractions import Fraction as F
import math
import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_legendre

def directions(m, alpha):
    phase = np.arange(2*m)*math.pi/m
    targets = np.column_stack([np.sin(alpha)*np.cos(phase), np.sin(alpha)*np.sin(phase),
                               np.full(2*m, np.cos(alpha))])
    vectors = (targets[1:m+1]-targets[:m])/2
    vectors = np.vstack([vectors,[0,0,np.cos(alpha)]])
    return targets, vectors

def min_mass(targets, axes):
    # t_j is generator mass and z_ij the signed response. Include arbitrary
    # extra axes so that the program is free to choose a different parent.
    k, n = len(targets), len(axes)
    eq = np.zeros((3*k,n+k*n))
    ub = np.zeros((2*k*n,n+k*n))
    for i in range(k):
        eq[3*i:3*i+3,n+i*n:n+(i+1)*n] = axes.T
        for j in range(n):
            z = n+i*n+j
            row = 2*(i*n+j)
            ub[row:row+2,j] = -1
            ub[row,z], ub[row+1,z] = 1,-1
    result = linprog(np.r_[np.ones(n),np.zeros(k*n)], A_ub=ub, b_ub=np.zeros(len(ub)),
                     A_eq=eq, b_eq=targets.ravel(), bounds=[(0,None)]*n+[(None,None)]*(k*n),
                     method="highs")
    assert result.success, result.message
    return result.fun, result.x[:n]

def harmonics():
    leg = [[F(1)],[F(0),F(1)]]
    for ell in range(1,32):
        coef = [F(0)]*(ell+2)
        for j,x in enumerate(leg[-1]):
            coef[j+1] += F(2*ell+1,ell+1)*x
        for j,x in enumerate(leg[-2]):
            coef[j] -= F(ell,ell+1)*x
        leg.append(coef)
    for ell,p in enumerate(leg):
        k = ell//2
        pzero = F((-1)**k*math.comb(2*k,k),4**k)
        if ell%2:
            integ = sum(c/F(i+1) for i,c in enumerate(p))
            expected = pzero/(2*k+2)
        else:
            integ = sum(c/F(i+2) for i,c in enumerate(p))
            expected = -pzero/((2*k-1)*(2*k+2))
        assert integ==expected and expected!=0
    return len(leg)

def main():
    rng = np.random.default_rng(301206)
    worst_mass = worst_support = worst_extra = 0.0
    count = 0
    for m in (2,3,4,6,8):
        for alpha in (0.17,0.58,1.13):
            targets, generators = directions(m,alpha)
            masses = np.linalg.norm(generators,axis=1)
            canonical = generators/masses[:,None]
            extra = rng.normal(size=(7,3))
            extra /= np.linalg.norm(extra,axis=1)[:,None]
            value, allocation = min_mass(targets,np.vstack([canonical,extra]))
            formula = np.cos(alpha)+m*np.sin(alpha)*np.sin(math.pi/(2*m))
            worst_mass = max(worst_mass,abs(value-formula))
            worst_extra = max(worst_extra,float(np.max(np.abs(allocation[len(canonical):]))))
            samples = rng.normal(size=(241,3))
            samples /= np.linalg.norm(samples,axis=1)[:,None]
            from_vertices = np.max(np.abs(samples @ targets.T),axis=1)
            from_generators = np.sum(np.abs(samples @ generators.T),axis=1)
            worst_support = max(worst_support,np.max(np.abs(from_vertices-from_generators)))
            count += len(samples)
    assert max(worst_mass,worst_extra,worst_support)<1e-8
    print(f"15 parent-mass LPs with 7 extra axes each; largest threshold-mass residual {worst_mass:.3e}.")
    print(f"Largest total weight on an individual extra axis {worst_extra:.3e}.")
    print(f"{count} prism support identities; largest residual {worst_support:.3e}.")
    print(f"{harmonics()} spherical multipliers integrated exactly with rational polynomial coefficients.")

    # A directed, nonsymmetric, zero-mean tetrahedral perturbation of a critical
    # parent simulates all original directions at relative visibility 1-delta.
    _, g = directions(3,0.58)
    lengths = np.linalg.norm(g,axis=1)
    canonical = np.vstack([g/lengths[:,None],-g/lengths[:,None]])
    weights = np.tile(lengths/(2*lengths.sum()),2)
    tetra = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/math.sqrt(3)
    tests = 0
    for delta in (0.0001,0.01,0.2):
        mu = np.r_[(1-delta)*weights,np.full(4,delta/4)]
        points = np.vstack([canonical,tetra])
        assert np.linalg.norm(mu @ points)<1e-14
        axis = tetra[0]
        for ell in range(13):
            target = weights @ eval_legendre(ell,canonical @ axis)
            actual = mu @ eval_legendre(ell,points @ axis)
            k = ell//2
            pzero = (-1)**k*math.comb(2*k,k)/4**k
            mult = (pzero/(2*k+2) if ell%2 else -pzero/((2*k-1)*(2*k+2)))
            bound = delta+2*math.sqrt(delta) if ell%2 else delta
            assert abs(mult*(actual-target)) <= bound+1e-12
            tests += 1
    print(f"{tests} directed harmonic checks on nonsymmetric perturbed parents.")

if __name__ == "__main__":
    main()
