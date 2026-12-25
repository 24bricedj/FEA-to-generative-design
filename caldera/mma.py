"""
Method of Moving Asymptotes (Svanberg, 1987).

    MMA              Phase 9   mma.py              one volume constraint
    MMAConstrained   Phase 9   mma_constrained.py  one constraint with slopes of any sign
    MMAMulti         new                           any number of constraints at once
    GCMMA            new                           the same, with every step checked

Each function is replaced by a separable approximation that matches its value and slope
at the current design:

    positive slope  ->  p/(U - x)        p = (U - x)^2 max(df, 0)
    negative slope  ->  q/(x - L)        q = (x - L)^2 max(-df, 0)

so for given multipliers every element has its own tiny problem with a closed-form
answer, x = (U + s L)/(1 + s) with s = sqrt(P/Q). MMAMulti keeps that formula exactly.
Only the search for the multipliers changes: bisection finds one number, and with
several constraints Newton's method finds them together (see LEARNING.md, section 2).
"""
import numpy as np


class MMA:
    """The moving asymptotes, and the update for one volume constraint."""

    def __init__(self, n, xmin=0.001, xmax=1.0, move=0.2,
                 asyinit=0.5, asydecr=0.7, asyincr=1.2):
        self.n, self.xmin, self.xmax, self.move = n, xmin, xmax, move
        self.asyinit, self.asydecr, self.asyincr = asyinit, asydecr, asyincr
        self.x1 = None          # design one iteration ago
        self.x2 = None          # design two iterations ago
        self.L = None
        self.U = None

    def asymptotes(self, x):
        """Walls L < x < U around each variable: closer where it oscillates (x0.7),
        farther where it moves steadily (x1.2)."""
        R = self.xmax - self.xmin
        if self.x2 is None:
            self.L = x - self.asyinit*R
            self.U = x + self.asyinit*R
        else:
            sgn = (x - self.x1)*(self.x1 - self.x2)      # + steady, - oscillating
            gamma = np.where(sgn < 0, self.asydecr, np.where(sgn > 0, self.asyincr, 1.0))
            self.L = x - gamma*(self.x1 - self.L)
            self.U = x + gamma*(self.U - self.x1)
        # keep the walls neither glued to x nor absurdly far (standard safeguard)
        self.L = np.clip(self.L, x - 10*R, x - 0.01*R)
        self.U = np.clip(self.U, x + 0.01*R, x + 10*R)

    def box(self, x):
        """The interval each variable may move in: inside the walls, inside
        [xmin, xmax], and within the move limit."""
        L, U = self.L, self.U
        alpha = np.maximum.reduce([np.full(self.n, self.xmin), L + 0.1*(x - L), x - self.move])
        beta = np.minimum.reduce([np.full(self.n, self.xmax), U - 0.1*(U - x), x + self.move])
        return alpha, beta

    def remember(self, x):
        self.x2 = self.x1
        self.x1 = x.copy()

    def update(self, x, dc, V, v_target, keep=None, void=None):
        """One step of: minimize c  s.t.  sum(x V) <= v_target, with dc <= 0."""
        self.asymptotes(x)
        L, U = self.L, self.U
        alpha, beta = self.box(x)
        q = -(x - L)**2*dc + 1e-30
        p = (U - x)**2*V
        l1, l2 = 0.0, 1e9
        while (l2 - l1)/(l1 + l2 + 1e-30) > 1e-4:
            lmid = 0.5*(l1 + l2)
            s = np.sqrt(lmid*p/q)
            x_new = np.clip((U + s*L)/(1 + s), alpha, beta)
            if keep is not None:
                x_new[keep] = 1.0
            if void is not None:
                x_new[void] = self.xmin
            if (x_new*V).sum() > v_target:
                l1 = lmid
            else:
                l2 = lmid
        self.remember(x)
        return x_new


class MMAConstrained(MMA):
    """minimize f0  subject to  f1 <= 0, by bisection on one multiplier."""

    def objective_terms(self, x, df0):
        """p0 and q0, with Svanberg's small regularization, which keeps every
        element's problem strictly convex even where the slope is almost zero."""
        reg = 1e-5/(self.xmax - self.xmin)
        up, down = np.maximum(df0, 0), np.maximum(-df0, 0)
        p0 = (self.U - x)**2*(1.001*up + 0.001*down + reg)
        q0 = (x - self.L)**2*(0.001*up + 1.001*down + reg)
        return p0, q0

    def update_c(self, x, df0, f1, df1, keep=None):
        """One step. Around x both functions are replaced by sums of p/(U - x) + q/(x - L), one term per element. For
        a given multiplier the best x then follows element by element, and bisection finds the multiplier
        at which the approximate constraint is just met. Elements in `keep` stay solid."""
        self.asymptotes(x)
        L, U = self.L, self.U
        alpha, beta = self.box(x)
        p0, q0 = self.objective_terms(x, df0)
        p1 = (U - x)**2 * np.maximum(df1, 0)
        q1 = (x - L)**2 * np.maximum(-df1, 0)
        r1 = f1 - np.sum(p1/(U - x) + q1/(x - L))

        def f1_approx(xn):
            return r1 + np.sum(p1/(U - xn) + q1/(xn - L))

        def x_of(lam):
            s = np.sqrt((p0 + lam*p1)/(q0 + lam*q1))
            xn = np.clip((U + s*L)/(1 + s), alpha, beta)
            if keep is not None:
                xn[keep] = 1.0
            return xn

        if f1_approx(x_of(0.0)) <= 0:
            x_new = x_of(0.0)
        else:
            l1, l2 = 0.0, 1e9
            for _ in range(100):
                lmid = 0.5*(l1 + l2)
                if f1_approx(x_of(lmid)) > 0:
                    l1 = lmid
                else:
                    l2 = lmid
            x_new = x_of(l2)
        self.remember(x)
        return x_new


class MMAMulti(MMAConstrained):
    """minimize f0  subject to  f_i <= 0  for i = 1 .. m.

    For multipliers lam >= 0, x(lam) is the closed form above with
    P = p0 + sum lam_i p_i and Q = q0 + sum lam_i q_i. The right multipliers maximize the
    dual function W(lam), whose slope is simply the approximated constraint values at
    x(lam): a violated constraint pushes its multiplier up, a satisfied one lets it fall
    to zero. W is concave, so Newton's method climbs it reliably.

    If no design inside the move limits can satisfy every constraint, the multipliers
    would run off to infinity. Each constraint therefore gets a slack y_i with the price
    c y_i + y_i^2/2, which caps lam_i near c. The step then reduces the violation as much
    as it can instead of failing.
    """
    PRICE = 1000.0

    def update_m(self, x, df0, f, df, locked=None):
        """One step.

        Parameters
        ----------
        x : (n,) array
            Current design.
        df0 : (n,) array
            Gradient of the objective (scale it so the objective is of order 1).
        f : (m,) array
            Constraint values; satisfied when <= 0. Scale them as value/limit - 1.
        df : (m, n) array
            Constraint gradients.
        locked : (n,) bool array, optional
            Variables that must keep their current value.
        """
        f, df = np.atleast_1d(np.asarray(f, float)), np.atleast_2d(df)
        self.asymptotes(x)
        L, U = self.L, self.U
        p0, q0 = self.objective_terms(x, df0)
        p = (U - x)**2*np.maximum(df, 0)                         # (m, n)
        q = (x - L)**2*np.maximum(-df, 0)
        r = f - np.sum(p/(U - x) + q/(x - L), axis=1)
        xn = self.solve_subproblem(x, p0, q0, p, q, r, locked)
        self.remember(x)
        return xn

    def solve_subproblem(self, x, p0, q0, p, q, r, locked=None):
        """The design that minimizes the approximate objective within the approximate
        constraints r_i + sum_j p_ij/(U_j - x_j) + q_ij/(x_j - L_j) <= 0."""
        L, U = self.L, self.U
        alpha, beta = self.box(x)
        if locked is not None:
            alpha[locked] = beta[locked] = x[locked]

        def x_of(lam):
            s = np.sqrt((p0 + lam @ p)/(q0 + lam @ q))
            return np.clip((U + s*L)/(1 + s), alpha, beta)

        def dual(lam):
            """W(lam), its slope, and the x that goes with it."""
            xn = x_of(lam)
            y = np.maximum(lam - self.PRICE, 0.0)
            g = r + np.sum(p/(U - xn) + q/(xn - L), axis=1)
            W = np.sum(p0/(U - xn) + q0/(xn - L)) + lam @ g - 0.5*y @ y
            return W, g - y, xn

        lam = getattr(self, "lam", np.zeros(len(r))).copy()
        if len(lam) != len(r):
            lam = np.zeros(len(r))
        W, slope, xn = dual(lam)
        for _ in range(100):
            push = np.where(lam > 0, slope, np.maximum(slope, 0.0))   # uphill, staying >= 0
            if np.abs(push).max() < 1e-9:
                break
            on = push != 0
            # curvature of W: only variables that are free to move contribute
            a, b = U - xn, xn - L
            inside = (xn > alpha) & (xn < beta)
            curve = 2*(p0 + lam @ p)/a**3 + 2*(q0 + lam @ q)/b**3
            G = (p[on]/a**2 - q[on]/b**2)*inside
            H = (G/curve) @ G.T + np.diag((lam[on] > self.PRICE).astype(float))
            H += np.eye(on.sum())*(1e-10*np.trace(H) + 1e-14)
            step = np.zeros_like(lam)
            step[on] = np.linalg.solve(H, slope[on])
            step = np.clip(step, -10*(lam + 1), 10*(lam + 1))         # no wild first step
            t, moved = 1.0, False
            for _ in range(40):
                trial = np.maximum(lam + t*step, 0.0)
                W2, slope2, xn2 = dual(trial)
                if W2 > W or np.abs(trial - lam).max() == 0:
                    moved = np.abs(trial - lam).max() > 0
                    break
                t *= 0.5
            if not moved:
                break
            lam, W, slope, xn = trial, W2, slope2, xn2
        self.lam = lam
        return xn


class GCMMA(MMAMulti):
    """The globally convergent version (Svanberg, 2002): every step is checked.

    An approximation f~ matches f at the current design, but it can be too optimistic
    further out. Stress is a typical case: the step looks fine, the real stress lands over
    the limit, the next step repairs that with extra material, and the design wanders. So
    after each step the real values are compared with the promised ones. If f~ was below
    f somewhere, curvature is added to that f~ and the step is taken again, shorter.

    The added curvature raa enters p and q equally,

        p = (U - x)^2 (max(df, 0) + raa/R),     q = (x - L)^2 (max(-df, 0) + raa/R),

    which leaves the value and slope at x alone and raises f~ elsewhere by raa d(x_new),
    where d = sum (U - L)(x_new - x)^2 / ((U - x_new)(x_new - L) R). The closed form for
    x_new does not change. An accepted step from a feasible design is feasible and lighter.

    A limit that curves strongly here also does so one step further. So the next step starts with
    half of the curvature this one needed, and usually has to be repeated once instead of three times.
    """
    MAX_TRIES = 10
    KEPT = 0.5
    raa = 0.0

    def step(self, x, f0, df0, f, df, values, locked=None):
        """One checked step.

        Parameters
        ----------
        f0, df0, f, df :
            Objective and constraints at x, with gradients, as in update_m.
        values : function
            values(x_new) -> (f0, f): the real values at a trial design, scaled the same way.
        """
        g = np.vstack([df0, np.atleast_2d(df)])                       # objective first
        v = np.r_[f0, f]
        self.asymptotes(x)
        L, U, R = self.L, self.U, self.xmax - self.xmin
        raa = np.maximum(0.1*np.abs(g).mean(axis=1)*R, 1e-12)         # Svanberg's starting value
        raa = np.maximum(raa, self.KEPT*self.raa)
        up, down = np.maximum(g, 0), np.maximum(-g, 0)
        for self.tries in range(1, self.MAX_TRIES + 1):
            p = (U - x)**2*(1.001*up + 0.001*down + raa[:, None]/R)
            q = (x - L)**2*(0.001*up + 1.001*down + raa[:, None]/R)
            r = v - np.sum(p/(U - x) + q/(x - L), axis=1)
            xn = self.solve_subproblem(x, p[0], q[0], p[1:], q[1:], r[1:], locked)
            promised = r + np.sum(p/(U - xn) + q/(xn - L), axis=1)
            real = values(xn)
            real = np.r_[real[0], real[1]]
            short = real - promised                                   # > 0: too optimistic
            if (short <= 1e-7*np.maximum(np.abs(v), np.abs(g).sum(axis=1)*1e-3)).all():
                break
            d = np.sum((U - L)*(xn - x)**2/((U - xn)*(xn - L)*R))
            need = np.where(short > 0, 1.1*(raa + short/max(d, 1e-300)), raa)
            raa = np.minimum(need, 10*raa)
        self.raa = raa
        self.remember(x)
        return xn
