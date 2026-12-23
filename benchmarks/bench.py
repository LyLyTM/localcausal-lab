"""Benchmark tables for localcausal-lab. Run: python3 -m benchmarks.bench"""
import itertools
import random
from collections import Counter
from fractions import Fraction as F

from localcausal.core import SCM, ball, random_scm, skeleton, v_structures


def table1_radius():
    print("== 1. Local ball radius vs global skeleton (target=0, cycles+latents) ==")
    for n, p in [(8, 0.15), (8, 0.30), (10, 0.12)]:
        rng = random.Random(3)
        N = 120
        st = {r: [0, 0, 0, 0] for r in (1, 2, 3)}
        gq = 0
        for _ in range(N):
            s = random_scm(rng, n=n, p_edge=p)
            ta = s.true_adjacency()
            gadj, _, q, _ = skeleton(s, range(n))
            gq += q
            for r in (1, 2, 3):
                reg = ball(ta, 0, r)
                ladj, _, lq, _ = skeleton(s, reg)
                diff = len(ladj[0] ^ gadj[0])
                d = st[r]
                d[0] += diff > 0
                d[1] += diff
                d[2] += lq
                d[3] += len(reg)
        print(f" n={n} p={p}: global queries/graph={gq/N:.1f}")
        for r, d in st.items():
            print(f"  r={r}: graphs differing from global {d[0]}/{N}, "
                  f"edge diffs {d[1]}, queries/graph {d[2]/N:.1f} "
                  f"({d[2]/max(gq,1):.3f} of global), region {d[3]/N:.2f}/{n}")


def table2_regimes():
    print("== 2. Separability census by regime (n=6, 120 graphs each) ==")
    regimes = [("DAG", dict(cyclic=False, n_latent=(0,))),
               ("DAG+latent", dict(cyclic=False)),
               ("cycle", dict(n_latent=(0,))),
               ("cycle+latent", dict())]
    for name, kw in regimes:
        rng = random.Random(11)
        adj_sep = adj_tot = non_insep = non_tot = fp = fn = 0
        for _ in range(120):
            s = random_scm(rng, n=6, p_edge=0.25, **kw)
            ta = s.true_adjacency()
            adj, _, _, _ = skeleton(s, range(6))
            for x, y in itertools.combinations(range(6), 2):
                separable = s.min_sepset_size(x, y) is not None
                if y in ta[x]:
                    adj_tot += 1
                    adj_sep += separable
                else:
                    non_tot += 1
                    non_insep += not separable
                fp += y in adj[x] and y not in ta[x]
                fn += y not in adj[x] and y in ta[x]
        print(f" {name}: adjacent-but-separable {adj_sep}/{adj_tot} "
              f"({adj_sep/adj_tot:.3f}), nonadjacent-but-inseparable "
              f"{non_insep}/{non_tot} ({non_insep/non_tot:.3f}), "
              f"skeleton FP={fp} FN={fn}")


def table3_motifs():
    print("== 3. Motifs: what cycles/latents do to separability ==")
    motifs = [
        ("collider 0->2<-1", SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3))]), (0, 1)),
        ("collider+feedback 2->0",
         SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3)), (2, 0, F(1, 4))]), (0, 1)),
        ("chain 0->1->2", SCM(3, [(0, 1, F(1, 2)), (1, 2, F(1, 3))]), (0, 2)),
        ("latent 0<-L->1", SCM(2, [], [[(0, F(1, 2)), (1, F(1, 3))]]), (0, 1)),
        ("square cycle 0->1->2->3->0",
         SCM(4, [(0, 1, F(1, 2)), (1, 2, F(1, 3)), (2, 3, F(1, 2)),
                 (3, 0, F(1, 3))]), (0, 2)),
        ("direct+latent cancellation c=-2/15",
         SCM(2, [(0, 1, F(-2, 15))], [[(0, F(1, 2)), (1, F(1, 3))]]), (0, 1)),
    ]
    for name, s, (x, y) in motifs:
        print(f" {name}: pair ({x},{y}) marginal cov={s.sigma[x][y]}, "
              f"separating sets={s.separating_sets(x, y)}")


def table4_sepset_cap():
    print("== 4. Minimum separating-set size and conditioning cap (n=7) ==")
    rng = random.Random(5)
    cnt = Counter()
    capdiff = {k: 0 for k in range(5)}
    capq = {k: 0 for k in range(5)}
    N = 80
    for _ in range(N):
        s = random_scm(rng, n=7, p_edge=0.25)
        full, _, _, _ = skeleton(s, range(7))
        for x, y in itertools.combinations(range(7), 2):
            cnt[s.min_sepset_size(x, y)] += 1
        for k in range(5):
            adj, _, q, _ = skeleton(s, range(7), max_cond=k)
            capq[k] += q
            capdiff[k] += sum(1 for x, y in itertools.combinations(range(7), 2)
                              if (y in adj[x]) != (y in full[x]))
    total = sum(cnt.values())
    print(" min |sepset| distribution:",
          {k: f"{v} ({v/total:.3f})" for k, v in
           sorted(cnt.items(), key=lambda kv: (kv[0] is None, kv[0]))})
    for k in range(5):
        print(f"  cap={k}: edge diffs vs uncapped/graph {capdiff[k]/N:.2f}, "
              f"queries/graph {capq[k]/N:.1f}")


def table5_vstructures():
    print("== 5. V-structure rule accuracy by regime (n=6, 100 graphs) ==")
    regimes = [("DAG", dict(cyclic=False, n_latent=(0,))),
               ("DAG+latent", dict(cyclic=False)),
               ("cycle", dict(n_latent=(0,))),
               ("cycle+latent", dict())]
    for name, kw in regimes:
        rng = random.Random(13)
        tot = true = 0
        for _ in range(100):
            s = random_scm(rng, n=6, p_edge=0.25, **kw)
            adj, sep, _, _ = skeleton(s, range(6))

            def arrow(u, v):
                return (any(e[0] == u and e[1] == v for e in s.edges) or
                        any({t[0][0], t[1][0]} == {u, v} for t in s.latents))

            for a, b, c in v_structures(adj, sep):
                tot += 1
                true += arrow(a, b) and arrow(c, b)
        print(f" {name}: v-structures with both arrowheads truly into middle "
              f"{true}/{tot} ({true/max(tot,1):.3f})")


def table6_near_cancellation():
    print("== 6. Near-cancellation: exact edge, vanishing signal ==")
    for eps in [F(1, 10), F(1, 100), F(1, 1000), F(1, 10000)]:
        s = SCM(2, [(0, 1, F(-2, 15) + eps)],
                [[(0, F(1, 2)), (1, F(1, 3))]])
        print(f" eps={float(eps):.4f}: cov={s.sigma[0][1]} "
              f"partial-corr^2={float(s.partial_corr_sq(0, 1)):.3e}")
    print(" threshold CI (|partial corr| < tau => independent), n=7 census:")
    for tau2 in [F(0), F(1, 10000), F(1, 1000), F(1, 100)]:
        rng = random.Random(17)
        diff = 0
        N = 60
        for _ in range(N):
            s = random_scm(rng, n=7, p_edge=0.25)
            exact, _, _, _ = skeleton(s, range(7))
            approx, _, _, _ = skeleton(
                s, range(7),
                ci=lambda x, y, c, s=s, t=tau2: s.partial_corr_sq(x, y, c) < t
                if t else s.independent(x, y, c))
            diff += sum(1 for x, y in itertools.combinations(range(7), 2)
                        if (y in approx[x]) != (y in exact[x]))
        print(f"  tau^2={float(tau2):.4f}: edge diffs vs exact/graph {diff/N:.2f}")


def table7_screening():
    print("== 7. Region estimation: marginal-dependence screening vs oracle ball ==")
    rng = random.Random(9)
    N = 100
    stats = {"screen": [0, 0, 0], "ball1": [0, 0, 0], "ball2": [0, 0, 0]}
    gq = 0
    for _ in range(N):
        s = random_scm(rng, n=8, p_edge=0.18)
        ta = s.true_adjacency()
        gadj, _, q, _ = skeleton(s, range(8))
        gq += q
        regions = {
            "screen": {0} | {x for x in range(8) if x and s.sigma[0][x] != 0},
            "ball1": ball(ta, 0, 1),
            "ball2": ball(ta, 0, 2),
        }
        for name, reg in regions.items():
            ladj, _, lq, _ = skeleton(s, reg)
            d = stats[name]
            d[0] += len(ladj[0] ^ gadj[0])
            d[1] += lq
            d[2] += len(reg)
    print(f" global queries/graph={gq/N:.1f}")
    for name, d in stats.items():
        print(f" {name}: target-edge diffs/graph {d[0]/N:.3f}, "
              f"queries/graph {d[1]/N:.1f}, region {d[2]/N:.2f}/8")


def table8_feedback_strength():
    print("== 8. Feedback strength: collider pair 0,1 as 2->0 coefficient grows ==")
    for t in [F(0), F(1, 100), F(1, 10), F(1, 4), F(1, 2)]:
        s = SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3)), (2, 0, t)])
        vals = {c: s.partial_cov(0, 1, c) for c in [(), (2,)]}
        print(f" t={t}: cov(0,1)={vals[()]} pcov(0,1|2)={vals[(2,)]} "
              f"separable={s.min_sepset_size(0, 1) is not None}")


if __name__ == "__main__":
    table1_radius()
    table2_regimes()
    table3_motifs()
    table4_sepset_cap()
    table5_vstructures()
    table6_near_cancellation()
    table7_screening()
    table8_feedback_strength()
