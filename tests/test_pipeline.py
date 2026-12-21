import numpy as np, pytest
from nr_rrm.config import SolverConfig, GAConfig, SAConfig
from nr_rrm.link_adaptation import LinkAdaptation
from nr_rrm.simulator import Scenario, build_instance
from nr_rrm.problem import make_problem
from nr_rrm.snapshots import snapshot_ctx, brute_force
from nr_rrm.heuristics import run_ga, run_sa
from nr_rrm.analytics import md1_sojourn_slots, md1_slot_sim
from nr_rrm.queues import FlowQueue
from nr_rrm.stats import clopper_pearson, rule_of_three_n, paired_diff
from nr_rrm.pdsch import tbs_bits


@pytest.fixture(scope="module")
def la():
    return LinkAdaptation()


@pytest.fixture(scope="module")
def tiny(la):
    inst = build_instance(Scenario(n_ue=4, meas_slots=60, warmup_slots=40, window_slots=40), 3, la)
    rng = np.random.default_rng(0)
    c = snapshot_ctx(inst, 10, rng, n_ue=4)
    c.rg, c.smin, c.mmax, c.pg = c.rg[:, :5], c.smin[:, :5], c.mmax[:, :5], c.pg[:5]
    return c


@pytest.mark.parametrize("mode", ["single_mcs", "additive"])
def test_ga_sa_match_bruteforce(la, tiny, mode):
    p = make_problem(tiny, la, SolverConfig(), mode)
    _, bv = brute_force(p)
    og, _ = run_ga(p, GAConfig(population=60, generations=60), np.random.default_rng(1))
    os_, _ = run_sa(p, SAConfig(), np.random.default_rng(1))
    assert p.objective_one(og) >= bv - 1e-6 * abs(bv) - 1e-6
    assert p.objective_one(os_) >= bv - 1e-6 * abs(bv) - 1e-6


def test_milp_matches_bruteforce(la, tiny):
    gp = pytest.importorskip("gurobipy")
    from nr_rrm.gurobi_env import make_env
    from nr_rrm.milp import solve_slot
    env, _ = make_env()
    p = make_problem(tiny, la, SolverConfig(), "single_mcs")
    o, info = solve_slot(p, env, SolverConfig(), "B")
    assert abs(p.objective_one(o) - brute_force(p)[1]) < 1e-6 * max(1, abs(brute_force(p)[1]))


def test_md1_agreement():
    th = md1_sojourn_slots(0.1, 4.0)
    sim = md1_slot_sim(0.1, 4000.0, 1000.0, n_slots=60000)
    assert abs(sim - th) < 0.8        # slot discretisation adds < 1 slot


def test_queue_fifo_conserves_bits():
    q = FlowQueue(limit_bits=1600.0)
    assert q.push(0, 1000.0) and q.push(1, 500.0) and not q.push(1, 500.0)   # third is a congestion drop
    done = q.serve(1200.0, 2)
    assert done == [(3, 1000.0)] and abs(q.bits - 300.0) < 1e-9 and q.drop_pkts == 1


def test_stats():
    lo, hi = clopper_pearson(0, 3000)
    assert lo == 0 and abs(hi - 1.0 + 0.025 ** (1 / 3000)) < 1e-6
    assert rule_of_three_n(1e-6) == 2995733
    r = paired_diff([2, 3, 4], [1, 1, 1]); assert r["mean"] == pytest.approx(2.0)


def test_tbs_peak(la):
    assert tbs_bits(51, 28, 12, 12, 0) == 36896
