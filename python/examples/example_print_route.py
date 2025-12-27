import sys
import os
sys.path.append(os.path.dirname(os.path.dirname(__file__)))

from rrplib.RRP import RRP
from rrplib.print_path import monitor_callback,history

from pymoo.algorithms.soo.nonconvex.ga import GA
from pymoo.optimize import minimize
from pymoo.termination import get_termination


tree_file = "trees/RRP1_tree.json"

problem = RRP(
    tree_file=tree_file,
    wp=1.0,
    ws=1.0,
    anneal=True,
    generations=60
)

algorithm = GA(pop_size=20)
termination = get_termination("n_gen", problem.generations)

result = minimize(
    problem,
    algorithm,
    termination,
    callback=monitor_callback,
    verbose=True
)

if history['found_routes']:
    print("Valid routes found:")
    for i, (gen, fx, smiles, route) in enumerate(history['found_routes'], 1):
        print(f"n_gen:{gen}\nroute:{route}")
else:
    print("No valid starting material routes found.")