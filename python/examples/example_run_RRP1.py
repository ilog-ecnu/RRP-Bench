import sys
import os
sys.path.append(os.path.dirname(os.path.dirname(__file__)))

from rrplib.RRP import RRP, update_generation
from pymoo.algorithms.soo.nonconvex.ga import GA
from pymoo.optimize import minimize
from pymoo.termination import get_termination
import numpy as np

tree_file = "trees/RRP1_tree.json"

problem = RRP(
    tree_file=tree_file,
    wp=1.0,
    ws=1.0,
    anneal=True,
    generations=60
)

algorithm = GA(pop_size=30)
termination = get_termination("n_gen", problem.generations)

result = minimize(
    problem,
    algorithm,
    termination,
    callback=update_generation,
    verbose=True
)

best_path = np.round(result.X).astype(int).tolist()
print("\nBest path:", best_path)
print("Best objective:", float(result.F[0]))
