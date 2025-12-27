# tree_model.py
import json
import numpy as np
import math
from typing import List, Dict, Any, Tuple

class CompactTreeParallel:
    def __init__(self, k: int = 10, max_layer: int = 5):
        self.k = k
        self.max_layer = max_layer
        self.tree_data = []
        self.is_generated = False

    def get_layer_and_offset(self, index: int):
        total = 0
        for layer in range(self.max_layer):
            num_nodes = self.k ** layer
            if index < total + num_nodes:
                return layer, index - total
            total += num_nodes
        raise ValueError("Index out of range!")

    def get_children_indices(self, index: int) -> List[int]:
        layer, offset = self.get_layer_and_offset(index)
        if layer >= self.max_layer - 1:
            return []
        next_layer_start = (self.k ** (layer + 1) - 1) // (self.k - 1)
        child_start = offset * self.k
        return [
            next_layer_start + child_start + i
            for i in range(self.k)
            if next_layer_start + child_start + i < len(self.tree_data)
        ]

    # def get_child_info_by_index(self, parent_index: int, path_choice: int) -> Tuple[int, Any] | None:
    def get_child_info_by_index(self, parent_index: int, path_choice: int):
            children_indices = self.get_children_indices(parent_index)
            idx = int(path_choice) 
            if not children_indices or idx >= len(children_indices):
                return None
            
            child_index = children_indices[idx]
            return child_index, self.tree_data[child_index]

    def load_from_file(self, filename: str):
        with open(filename, 'r', encoding='utf-8') as f:
            data = json.load(f)

        self.k = data['metadata']['k']
        self.max_layer = data['metadata']['max_layer']
        self.tree_data = [(t[0], t[1], t[2]) for t in data['tree_data']]
        self.is_generated = True
        
        return self.k, self.max_layer, data['metadata']['starting_materials'], self.tree_data[0][0]

EPS = 1e-12

def avg_max_sim_per_group(next_smiles: str, sim: list) -> float:
    sub_smiles = [s for s in next_smiles.split('.') if s.strip()]
    m = len(sub_smiles)
    if m == 0 or not sim:
        return 0.0
    n = len(sim) // m
    if n == 0:
        return 0.0
    groups = [sim[i*n:(i+1)*n] for i in range(m)]
    return sum(max(g) for g in groups) / len(groups)


def compute_S1_S2_original_style(tree_model: CompactTreeParallel, path: List[int], root_smiles: str):
    logps = []
    sims = []
    current_index = 0 
    for gene in path:
        result = tree_model.get_child_info_by_index(current_index, gene)
        
        if result is None:
            break 
        next_index, child_info = result
        next_smiles, prob, similarity = child_info
        
        logps.append(math.log(max(prob, EPS)))
        sim_val = avg_max_sim_per_group(next_smiles, similarity) 
        sims.append(float(np.clip(sim_val, 0.0, 1.0)))
        current_index = next_index
        
    S1 = np.mean(sims) if sims else 0.0
    S2 = np.mean(logps) if logps else 1e6 
    return float(S1), float(S2)

