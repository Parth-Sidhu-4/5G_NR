"""Run profiles. `smoke` = minutes (end-to-end wiring check), `pilot` = tens of minutes (report §23.1 pilot of
10,000 slots), `final` = the report's design (>=100,000 measured slots, 30 paired seeds): hours of compute -- the
optimisation-based schedulers (one MILP per slot) are therefore run on a shorter closed-loop horizon `opt_meas`
(paired with baselines on the SAME horizon), plus the snapshot studies. All numbers are inputs, not results."""
from dataclasses import dataclass, field, replace
from typing import Tuple


@dataclass(frozen=True)
class Profile:
    name: str
    n_ue: int = 20
    ue_sweep: Tuple[int, ...] = ()
    loads: Tuple[float, ...] = (0.8,)
    seeds: int = 2
    meas_slots: int = 2000
    warmup_slots: int = 4000
    window_slots: int = 4000
    opt_meas: int = 500                 # closed-loop horizon of MILP/GA/SA arms
    opt_warmup: int = 500
    opt_window: int = 1000
    opt_seeds: int = 1
    snapshots: int = 6                  # snapshot instances per study
    tiny_snapshots: int = 12
    ga_pop: int = 100
    ga_gens: int = 150
    milp_time_limit: float = 5.0
    tune_seeds: int = 2
    tune_ga: Tuple[Tuple[int, int], ...] = ((60, 60), (100, 150))
    tune_sa: Tuple[float, ...] = (0.90, 0.95)
    harq_packets: int = 100_000
    run_milp_b_closed_loop: bool = True
    ablation_seeds: int = 1
    ablation_meas: int = 1500


PROFILES = {
    "smoke": Profile("smoke", n_ue=10, loads=(0.8,), seeds=2, meas_slots=1200, warmup_slots=1200, window_slots=800,
                     opt_meas=150, opt_warmup=150, opt_window=100, snapshots=4, tiny_snapshots=6, ga_pop=60,
                     ga_gens=60, tune_ga=((40, 40), (60, 60)), tune_sa=(0.9,), harq_packets=20_000,
                     milp_time_limit=2.0, ablation_meas=600),
    "pilot": Profile("pilot", n_ue=20, ue_sweep=(10, 20, 40), loads=(0.7, 1.0), seeds=5, meas_slots=10000,
                     warmup_slots=4000, window_slots=4000, opt_meas=2000, opt_warmup=1000, opt_window=1000,
                     opt_seeds=2, snapshots=20, tiny_snapshots=30, ga_pop=200, ga_gens=300, tune_seeds=4,
                     tune_ga=((100, 200), (200, 400), (200, 800)), tune_sa=(0.90, 0.95, 0.98), harq_packets=1_000_000,
                     ablation_seeds=2, ablation_meas=6000),
    # `submission`: reduced-cost version of `final` sized for a laptop and a ~1 week deadline. Same methodology,
    # fewer seeds / shorter horizons / no 60-UE point. Runtimes are ESTIMATES (not measured on the final machine).
    "submission": Profile("submission", n_ue=20, ue_sweep=(10, 20, 40), loads=(0.7, 1.0), seeds=10,
                          meas_slots=20000, warmup_slots=4000, window_slots=4000, opt_meas=2000, opt_warmup=1000,
                          opt_window=1000, opt_seeds=8, snapshots=40, tiny_snapshots=100, ga_pop=200, ga_gens=800,
                          tune_seeds=6, tune_ga=((100, 200), (200, 400), (200, 800)), tune_sa=(0.90, 0.95, 0.98),
                          harq_packets=5_000_000, ablation_seeds=3, ablation_meas=6000),
    "final": Profile("final", n_ue=20, ue_sweep=(10, 20, 40, 60), loads=(0.5, 0.7, 0.9, 1.0, 1.1), seeds=30,
                     meas_slots=100000, warmup_slots=4000, window_slots=4000, opt_meas=10000, opt_warmup=4000,
                     opt_window=4000, opt_seeds=10, snapshots=100, tiny_snapshots=200, ga_pop=200, ga_gens=800,
                     tune_seeds=10, tune_ga=((100, 200), (200, 400), (200, 800), (400, 800)),
                     tune_sa=(0.90, 0.95, 0.98), harq_packets=20_000_000, ablation_seeds=10, ablation_meas=20000),
}