# RRP.py
import numpy as np
import math
from pymoo.core.problem import Problem
from pymoo.optimize import minimize
from pymoo.algorithms.soo.nonconvex.ga import GA
from pymoo.termination import get_termination
from rrplib.tree_model import CompactTreeParallel, compute_S1_S2_original_style

def update_generation(algorithm):
    algorithm.problem.current_gen = algorithm.n_gen

class RRP(Problem):
    def __init__(self, tree_file: str,
                 wp=1.0, ws=1.0,
                 anneal=True,
                 generations=30):
        self.tree_model = CompactTreeParallel()
        k, max_layer, starting_materials, root_smiles= self.tree_model.load_from_file(tree_file)
        super().__init__(n_var=max_layer - 1, n_obj=1, xl=0, xu=k - 1)
        self.wp = wp
        self.ws = ws
        self.anneal = anneal
        self.generations = generations
        self.current_gen = 1
        self.root_smiles = root_smiles
        self.starting_materials = starting_materials

    def _evaluate(self, X, out, *args, **kwargs):
        curr_gen = max(1, self.current_gen)

        if self.anneal:
            t = curr_gen / max(1, self.generations - 1)
            wp_now = (1 - t) * self.wp
            ws_now = (0.5 + 0.5 * t) * self.ws
        else:
            wp_now, ws_now = self.wp, self.ws

        fx = []
        for path in X:
            
            S1, S2 = compute_S1_S2_original_style(self.tree_model, path, self.root_smiles)
            raw_fx = -(wp_now * S2 + ws_now * S1)  
            decay_factor = 1 - 0.3 * math.log(curr_gen / (self.generations * 0.2) + 1e-10)
            final_fx = raw_fx * decay_factor
            fx.append(final_fx)

        out["F"] = np.array(fx).reshape(-1, 1)



if __name__ == "__main__":

    tree_file = "Salmeterol.json"

    problem = RRP(
        tree_file=tree_file,
        wp=1.0,            
        ws=1.0,            
        anneal=True,        
        generations=60  
    )

    algorithm = GA(pop_size=30) 

    termination = get_termination("n_gen", problem.generations)

    res = minimize(
        problem, 
        algorithm, 
        termination, 
        callback=update_generation, 
        verbose=True
    )

    print("\nBest path:", np.round(res.X).astype(int).tolist())
    print("Best objective value::", res.F[0])
