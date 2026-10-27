"""D1 research prototypes only: MP SDIRK3, ESDIRK4 and Radau IIA, fixed meshes.

Original implementation of published methods, not a production solve_ivp backend.
Alexander (1977), doi:10.1137/0714068; Kennedy & Carpenter (2003),
doi:10.1016/S0168-9274(02)00138-1; Radau: Butcher's IRK tutorial.
mpmath supplies MP arithmetic, Gauss-Jacobi nodes and LU. No source was ported.
"""
from dataclasses import dataclass
import time
import mpmath


@dataclass
class Work:
    steps: int = 0
    stages: int = 0
    rhs: int = 0
    jacobians: int = 0
    factorizations: int = 0
    linear_solves: int = 0
    factor_reuses: int = 0
    newton_iterations: int = 0
    newton_failures: int = 0
    rejected_steps: int = 0  # Fixed mesh: failures terminate, never silently retry.
    max_stage_residual: object = 0
    max_linear_residual: object = 0


class StudyFailure(RuntimeError):
    pass


def context(digits):
    c = mpmath.mp.clone()
    c.dps = digits + 15
    return c


def tableau(c, method):
    """All coefficients generated at working precision, never widened doubles."""
    if method == 'sdirk3':
        g = c.findroot(lambda x: 6*x**3-18*x*x+9*x-1, (c.mpf(2)/5, c.mpf(1)/2))
        if not c.mpf(1)/6 < g < c.mpf(1)/2:
            raise StudyFailure('wrong Alexander root')
        b = [-3*g*g/2+4*g-c.mpf(1)/4, 3*g*g/2-5*g+c.mpf(5)/4, g]
        return c.matrix([[g, 0, 0], [(1-g)/2, g, 0], b]), c.matrix(b), [g, (1+g)/2, c.one], None
    if method == 'esdirk4':
        # Kennedy & Carpenter ARK4(3)6L[2]SA implicit table, exact rationals.
        # SUNDIALS ARKODE Butcher catalogue, ARK436L2SA_DIRK_6_3_4.
        from fractions import Fraction as Q
        rows = [[], [Q(1,4),Q(1,4)], [Q(8611,62500),-Q(1743,31250),Q(1,4)],
                [Q(5012029,34652500),-Q(654441,2922500),Q(174375,388108),Q(1,4)],
                [Q(15267082809,155376265600),-Q(71443401,120774400),Q(730878875,902184768),Q(2285395,8070912),Q(1,4)],
                [Q(82889,524892),Q(0),Q(15625,83664),Q(69875,102672),-Q(2260,8211),Q(1,4)]]
        A=c.matrix([[c.mpf(v.numerator)/v.denominator for v in row]+[c.zero]*(6-len(row)) for row in rows])
        b=A[5,:].T
        return A,b,list(A*c.ones(6,1)),None
    if method not in ('radau3', 'radau5', 'radau9'):
        raise ValueError('unknown study method')
    s = int(method[5:])
    # Interior right-Radau nodes: roots of P_(s-1)^(1,0), mapped to [0,1].
    nodes, _ = c.gauss_quadrature(s-1, 'jacobi', 1, 0)
    nodes = [(x+1)/2 for x in nodes] + [c.one]
    # Monomial coefficients of each Lagrange basis, then integrate exactly in MP.
    basis = []
    for j, xj in enumerate(nodes):
        p = [c.one]
        for k, xk in enumerate(nodes):
            if k == j:
                continue
            q = [c.zero]*(len(p)+1)
            for i, v in enumerate(p):
                q[i] -= xk*v/(xj-xk)
                q[i+1] += v/(xj-xk)
            p = q
        basis.append([c.zero]+[v/(i+1) for i, v in enumerate(p)])
    def integral(j, x):
        return c.polyval(list(reversed(basis[j])), x)
    A = c.matrix([[integral(j, x) for j in range(s)] for x in nodes])
    b = c.matrix([integral(j, c.one) for j in range(s)])
    return A, b, nodes, basis


class Prototype:
    """Bounded simplified Newton; factors reused only inside one frozen step.

    Jacobian is frozen at (t,y) for the step. Nonlinear stage residuals are checked
    after every correction. No cross-step, precision or changed-matrix LU reuse.
    Diagonal mode is explicitly declared by the fixture, never inferred by size.
    """
    def __init__(self, c, method, rhs, jacobian, *, diagonal=False, max_newton=40, seconds=60):
        self.c, self.rhs, self.jacobian = c, rhs, jacobian
        self.method, self.diagonal = method, diagonal
        self.A, self.b, self.nodes, self.basis = tableau(c, method)
        self.work = Work()
        self.max_newton = max_newton
        self.deadline = time.perf_counter()+seconds
        self.tol = c.power(10, -c.dps+7)

    def check(self):
        if time.perf_counter() > self.deadline:
            raise StudyFailure('wall-time budget exceeded')

    def f(self, t, y):
        self.check()
        self.work.rhs += 1
        v = self.c.matrix(self.rhs(t, list(y)))
        if len(v) != len(y) or not all(self.c.isfinite(x) for x in v):
            raise StudyFailure('nonfinite RHS or shape mismatch')
        return v

    def factors(self, matrices):
        self.work.factorizations += len(matrices)
        # mpmath 1.3 LU primitives allow explicit within-step reuse. Private API:
        # study only, version recorded, pivot/residual behavior covered by tests.
        return [(M, *self.c.LU_decomp(M.copy())) for M in matrices]

    def linear(self, factor, r, reused):
        M, LU, piv = factor
        self.work.linear_solves += 1
        self.work.factor_reuses += bool(reused)
        x = self.c.U_solve(LU, self.c.L_solve(LU, r, piv))
        residual = self.c.norm(M*x-r, 'inf')/(1+self.c.norm(r, 'inf'))
        self.work.max_linear_residual = max(self.work.max_linear_residual, residual)
        if not self.c.isfinite(residual) or residual > self.tol:
            raise StudyFailure('linear residual exceeds working-precision budget')
        return x

    def step(self, t, y, h):
        c, A, b, nodes = self.c, self.A, self.b, self.nodes
        y = c.matrix(y)
        n, s = len(y), len(nodes)
        self.check()
        self.work.jacobians += 1
        J = self.jacobian(t, list(y))
        self.work.stages += s
        if self.method in ('sdirk3','esdirk4'):
            gamma=A[1,1]
            matrices = [c.matrix([[1-h*gamma*v]]) for v in J] if self.diagonal else [c.eye(n)-h*gamma*c.matrix(J)]
            factors = self.factors(matrices)
            K = []
            for i in range(s):
                base = y+h*sum((A[i,j]*K[j] for j in range(i)), c.zeros(n,1))
                if not A[i,i]:
                    K.append(self.f(t+nodes[i]*h,base))
                    continue
                z = base.copy()
                for iteration in range(self.max_newton):
                    fi = self.f(t+nodes[i]*h, z)
                    r = base+h*A[i,i]*fi-z
                    residual = c.norm(r,'inf')/(1+c.norm(z,'inf'))
                    if residual <= self.tol:
                        self.work.max_stage_residual = max(self.work.max_stage_residual, residual)
                        break
                    self.work.newton_iterations += 1
                    delta = c.matrix([self.linear(factors[k], c.matrix([r[k]]), iteration>0 or i>(1 if self.method=='esdirk4' else 0))[0] for k in range(n)]) if self.diagonal else self.linear(factors[0], r, iteration>0 or i>(1 if self.method=='esdirk4' else 0))
                    z += delta
                else:
                    self.work.newton_failures += 1
                    raise StudyFailure('SDIRK Newton iteration limit')
                K.append(fi)
            end = y+h*sum((b[j]*K[j] for j in range(s)), c.zeros(n,1))
            # Cubic Hermite extension, not a claim of stage-order dense output.
            f0, f1 = self.f(t,y), self.f(t+h,end)
            def dense(q):
                return (2*q**3-3*q*q+1)*y+(q**3-2*q*q+q)*h*f0+(-2*q**3+3*q*q)*end+(q**3-q*q)*h*f1
            def derivative(q):
                return ((6*q*q-6*q)*y+(3*q*q-4*q+1)*h*f0+(-6*q*q+6*q)*end+(3*q*q-2*q)*h*f1)/h
        else:
            if self.diagonal:
                matrices = [c.eye(s)-h*v*A for v in J]
            else:
                matrices = [c.matrix([[(1 if i==j and k==l else 0)-h*A[i,j]*J[k][l] for j in range(s) for l in range(n)] for i in range(s) for k in range(n)])]
            factors = self.factors(matrices)
            Z = [y.copy() for _ in range(s)]
            for iteration in range(self.max_newton):
                K = [self.f(t+nodes[i]*h,Z[i]) for i in range(s)]
                R = [y+h*sum((A[i,j]*K[j] for j in range(s)), c.zeros(n,1))-Z[i] for i in range(s)]
                residual = max(c.norm(r,'inf')/(1+c.norm(z,'inf')) for r,z in zip(R,Z))
                if residual <= self.tol:
                    self.work.max_stage_residual = max(self.work.max_stage_residual, residual)
                    break
                self.work.newton_iterations += 1
                if self.diagonal:
                    for k in range(n):
                        delta = self.linear(factors[k],c.matrix([r[k] for r in R]), iteration>0)
                        for i in range(s):
                            Z[i][k] += delta[i]
                else:
                    delta = self.linear(factors[0],c.matrix([r[k] for r in R for k in range(n)]), iteration>0)
                    for i in range(s):
                        for k in range(n):
                            Z[i][k] += delta[i*n+k]
            else:
                self.work.newton_failures += 1
                raise StudyFailure('Radau Newton iteration limit')
            end = y+h*sum((b[j]*K[j] for j in range(s)), c.zeros(n,1))
            def dense(q):
                weights = [c.polyval(list(reversed(p)),q) for p in self.basis]
                return y+h*sum((weights[j]*K[j] for j in range(s)), c.zeros(n,1))
            def derivative(q):
                weights = [c.polyval(list(reversed([i*v for i,v in enumerate(p)][1:])),q) for p in self.basis]
                return sum((weights[j]*K[j] for j in range(s)), c.zeros(n,1))
        dense.derivative = derivative
        self.work.steps += 1
        return end, dense


def analytic_fixture(c, name, n, stiffness):
    """Alternating slow/fast diagonal systems; gamma has no implemented lift.

    'coupled' rotates the two-state slow manifold through [[1,1],[1,-1]].
    The parameter is not called a measured spectral stiffness ratio.
    """
    lam = [c.one if i%2==0 else c.mpf(stiffness) for i in range(n)]
    transient = name == 'transient'
    nonpoly = name == 'gamma'
    def phi(t): return 1/(1+t)
    def exact(t):
        return c.matrix([phi(t)+(v*c.exp(-v*t)/(v+1-c.exp(-v*t)) if transient else 0) for v in lam])
    def rhs(t,y):
        e = [v-phi(t) for v in y]
        return [-phi(t)**2-v*z-(c.loggamma(2+z) if nonpoly else z*z) for v,z in zip(lam,e)]
    def jac(t,y):
        return [-v-(c.digamma(2+z-phi(t)) if nonpoly else 2*(z-phi(t))) for v,z in zip(lam,y)]
    end = c.mpf(10)/stiffness if transient else c.one
    if name == 'coupled':
        if n != 2: raise ValueError('coupled fixture has two states')
        P=c.matrix([[1,1],[1,-1]]); inv=P/2
        f0,j0,e0=rhs,jac,exact
        rhs=lambda t,y:list(P*c.matrix(f0(t,list(inv*c.matrix(y)))))
        jac=lambda t,y:(P*c.diag(j0(t,list(inv*c.matrix(y))))*inv).tolist()
        exact=lambda t:P*e0(t)
    return rhs,jac,exact,exact(0),end,name!='coupled'


def rg_fixture(c):
    """2-state frozen-spectator UV RG reduction of the reviewed 20-state source.

    Evolve normalized yt,yb only; fix 18 other normalized states to one; set
    g2=g3=0 and gy to UV fixed point. Reverse interval 0..-1/10, no events.
    This is neither the full original flow nor evidence of stiffness.
    """
    from physics_stage7_rg import beta, original_initial, FG, FY
    from wolfsymb.numerics.values import scalar
    scales=[scalar(x,c) for x in original_initial()]
    gy=4*c.pi*c.sqrt(c.mpf(6*FG.numerator)/(FG.denominator*41))
    fy=c.mpf(FY.numerator)/FY.denominator
    def rhs(t,z):
        rhs.calls += 1
        y=scales.copy()
        y[4]*=z[0]; y[5]*=z[1]
        out=beta(t,y,c,[gy,0,0],fy)
        return [out[4]/scales[4],out[5]/scales[5]]
    rhs.calls = 0
    def jac(t,z):
        # MP numerical differentiation, no machine coefficients; counted separately
        # by the runner as a callback Jacobian, not an analytic derivative claim.
        return c.matrix([[c.diff(lambda x:rhs(t,[x,z[1]])[i],z[0]), c.diff(lambda x:rhs(t,[z[0],x])[i],z[1])] for i in range(2)]).tolist()
    return rhs,jac,None,c.matrix([1,1]),-c.mpf(1)/10,False
