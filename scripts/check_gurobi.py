"""Smoke test: confirms the WLS licence works and prints version. Run: python -m scripts.check_gurobi"""
import gurobipy as gp
from gurobipy import GRB
from nr_rrm.gurobi_env import make_env, solver_record

env = make_env()
m = gp.Model("smoke", env=env)
x = m.addVars(3, vtype=GRB.BINARY)
m.addConstr(x.sum() <= 2)
m.setObjective(x[0] + 2 * x[1] + 3 * x[2], GRB.MAXIMIZE)
m.optimize()
print(solver_record(m))   # expect obj_val == 5.0
