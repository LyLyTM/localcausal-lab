"""Exact local causal discovery lab: cycles + latent variables.

Self-defined model (not a reproduction of any paper's algorithm):
linear SCM  X = B X + eps, unit-variance independent noise, rational
coefficients, possibly cyclic B with (I-B) invertible, plus latent
variables that are parents of observed pairs.  The observed covariance
is exact (Fraction).  Conditional independence X _|_ Y | S is decided by
the exact partial covariance being zero.

Discovery = PC-style skeleton phase (adjacency-restricted conditioning
sets, stable levels) plus the unshielded-triple v-structure rule.
"True adjacency" of two observed variables means a direct edge in
either direction or a shared latent parent.  A "local region" is the
ball of radius r around a target in the true-adjacency graph (oracle
region, to isolate the radius effect from region estimation).
"""
from fractions import Fraction as F
import itertools
import random


# ---------- exact linear algebra ----------

def mat_inv(A):
    n = len(A)
    M = [list(row) + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        d = M[c][c]
        M[c] = [x / d for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def mat_det(A):
    n = len(A)
    M = [list(row) for row in A]
    det = F(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c]:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det


# ---------- SCM ----------

class SCM:
    """edges: list of (src, dst, coeff) among observed 0..n-1.
    latents: list of [(target, coeff), (target, coeff)] latent parents."""

    def __init__(self, n, edges=(), latents=()):
        self.n = n
        self.edges = list(edges)
        self.latents = [list(t) for t in latents]
        m = n + len(self.latents)
        B = [[F(0)] * m for _ in range(m)]
        for a, b, c in self.edges:
            B[b][a] += F(c)
        for li, targets in enumerate(self.latents):
            for t, c in targets:
                B[t][n + li] += F(c)
        A = [[(F(1) if i == j else F(0)) - B[i][j] for j in range(m)]
             for i in range(m)]
        Ai = mat_inv(A)
        if Ai is None:
            raise ValueError("I-B singular: cyclic SCM has no covariance")
        self.sigma = [[sum(Ai[i][k] * Ai[j][k] for k in range(m))
                       for j in range(n)] for i in range(n)]
        self._pcov_cache = {}
        self._inv_cache = {}

    def true_adjacency(self):
        adj = {i: set() for i in range(self.n)}
        for a, b, _ in self.edges:
            adj[a].add(b)
            adj[b].add(a)
        for targets in self.latents:
            a, b = targets[0][0], targets[1][0]
            adj[a].add(b)
            adj[b].add(a)
        return adj

    def has_cycle(self):
        adj = {i: [] for i in range(self.n)}
        for a, b, _ in self.edges:
            adj[a].append(b)
        state = [0] * self.n

        def dfs(u):
            state[u] = 1
            for v in adj[u]:
                if state[v] == 1 or (state[v] == 0 and dfs(v)):
                    return True
            state[u] = 2
            return False

        return any(state[i] == 0 and dfs(i) for i in range(self.n))

    # ----- exact CI oracle -----

    def partial_cov(self, x, y, cond=()):
        cond = tuple(sorted(cond))
        key = (min(x, y), max(x, y), cond)
        if key in self._pcov_cache:
            return self._pcov_cache[key]
        S = self.sigma
        if not cond:
            val = S[x][y]
        else:
            if cond not in self._inv_cache:
                self._inv_cache[cond] = mat_inv(
                    [[S[i][j] for j in cond] for i in cond])
            si = self._inv_cache[cond]
            if si is None:
                raise ValueError("conditioning covariance singular")
            v = [S[x][j] for j in cond]
            w = [S[i][y] for i in cond]
            val = S[x][y] - sum(v[i] * si[i][j] * w[j]
                                 for i in range(len(cond))
                                 for j in range(len(cond)))
        self._pcov_cache[key] = val
        return val

    def independent(self, x, y, cond=()):
        return self.partial_cov(x, y, cond) == 0

    def partial_corr_sq(self, x, y, cond=()):
        """Squared partial correlation, exact Fraction in [0,1]."""
        c = self.partial_cov(x, y, cond)
        vx = self.partial_cov(x, x, cond)
        vy = self.partial_cov(y, y, cond)
        return c * c / (vx * vy)

    def separating_sets(self, x, y, pool=None):
        if pool is None:
            pool = range(self.n)
        pool = [p for p in pool if p not in (x, y)]
        out = []
        for k in range(len(pool) + 1):
            for cond in itertools.combinations(sorted(pool), k):
                if self.independent(x, y, cond):
                    out.append(cond)
        return out

    def min_sepset_size(self, x, y, pool=None):
        seps = self.separating_sets(x, y, pool)
        return min((len(s) for s in seps), default=None)


# ---------- discovery ----------

def skeleton(scm, variables, max_cond=None, ci=None):
    """PC-stable skeleton phase restricted to `variables`.
    ci(x, y, cond) -> bool decides independence (default exact oracle).
    Returns (adjacency dict, sepsets dict, n_queries, n_unique_queries)."""
    if ci is None:
        ci = scm.independent
    variables = sorted(variables)
    adj = {v: set(variables) - {v} for v in variables}
    sepsets = {}
    queries = 0
    seen = set()
    level = 0
    while True:
        if max_cond is not None and level > max_cond:
            break
        snapshot = {v: set(adj[v]) for v in variables}
        for x, y in itertools.combinations(variables, 2):
            if y not in adj[x]:
                continue
            for src in (x, y):
                cand = sorted(snapshot[src] - {x, y})
                if len(cand) < level:
                    continue
                done = False
                for cond in itertools.combinations(cand, level):
                    queries += 1
                    seen.add((x, y, cond))
                    if ci(x, y, cond):
                        adj[x].discard(y)
                        adj[y].discard(x)
                        sepsets[(x, y)] = cond
                        sepsets[(y, x)] = cond
                        done = True
                        break
                if done:
                    break
        level += 1
        if all(len(adj[v]) - 1 < level for v in variables):
            break
        if level > len(variables):
            break
    return adj, sepsets, queries, len(seen)


def v_structures(adj, sepsets):
    """Unshielded triples a-b-c with b not in sepset(a,c) -> a->b<-c."""
    out = []
    for b in sorted(adj):
        for a, c in itertools.combinations(sorted(adj[b]), 2):
            if c in adj[a]:
                continue
            sep = sepsets.get((a, c))
            if sep is not None and b not in sep:
                out.append((a, b, c))
    return out


def ball(adj, target, radius):
    region = {target}
    frontier = {target}
    for _ in range(radius):
        frontier = set().union(*[adj[v] for v in frontier]) - region \
            if frontier else set()
        region |= frontier
    return region


# ---------- random graph generation ----------

COEFFS = [F(1, 2), F(-1, 3), F(2, 3), F(-1, 2), F(1, 3), F(3, 4), F(-2, 5)]


def random_scm(rng, n=7, p_edge=0.22, cyclic=True, n_latent=(0, 1, 1, 2)):
    while True:
        edges = []
        for a in range(n):
            for b in range(n):
                if a == b:
                    continue
                if not cyclic and a > b:
                    continue
                if rng.random() < p_edge:
                    edges.append((a, b, rng.choice(COEFFS)))
        latents = []
        for _ in range(rng.choice(n_latent)):
            t = rng.sample(range(n), 2)
            latents.append([(t[0], rng.choice(COEFFS)),
                            (t[1], rng.choice(COEFFS))])
        try:
            return SCM(n, edges, latents)
        except ValueError:
            continue


def edge_set(adj, variables=None):
    if variables is None:
        variables = adj.keys()
    return {(x, y) for x in variables for y in adj[x] if x < y}
