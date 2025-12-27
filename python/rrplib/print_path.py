import numpy as np
from pymoo.optimize import minimize
from pymoo.algorithms.soo.nonconvex.ga import GA
from pymoo.termination import get_termination

from rrplib.RRP import RRP

def all_subsmiles_in_building_blocks(smiles: str, building_blocks: set) -> bool:
    sub_molecules = [s.strip() for s in smiles.split('.') if s.strip()]
    return all(sub in building_blocks for sub in sub_molecules)

history = {
    'found_routes': [],           
    'found_generations': set()    
}

def monitor_callback(algorithm):
    problem = algorithm.problem
    problem.current_gen = algorithm.n_gen

    pop_fx = algorithm.pop.get("F")
    pop_X = algorithm.pop.get("X")

    best_idx = np.argmin(pop_fx)
    best_fx = float(pop_fx[best_idx][0])
    best_path = np.round(pop_X[best_idx]).astype(int)

    current_index = 0
    current_smiles = problem.root_smiles
    path_taken = []

    for gene in best_path:
        
        result = problem.tree_model.get_child_info_by_index(current_index, gene)
        
        if result is None:
            break

        next_index, child_info = result
        
        next_smiles = child_info[0]

        current_index = next_index
        current_smiles = next_smiles
        path_taken.append(int(gene))

        if all_subsmiles_in_building_blocks(current_smiles, problem.starting_materials):
            
            if algorithm.n_gen not in history['found_generations']:
                history['found_generations'].add(algorithm.n_gen)
                history['found_routes'].append((algorithm.n_gen, best_fx, current_smiles, path_taken.copy()))
            
            break 

if __name__ == "__main__":

    tree_file = "tree/Febuxostat.json"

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
        callback=monitor_callback,
        verbose=True
    )

    if history['found_routes']:
        print("Valid routes found:")
        for i, (gen, fx, smiles, route) in enumerate(history['found_routes'], 1):
            print(f"n_gen:{gen}\nroute:{route}")
    else:
        print("No valid starting material routes found.")