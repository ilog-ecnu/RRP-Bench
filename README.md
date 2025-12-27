# 🔬 RRP-Bench: Benchmarking Optimization for Molecule Retrosynthesis 🚀

Welcome to **RRP-Bench**, an offline, fully reproducible benchmark designed for evaluating search and optimization algorithms in **multi-step chemical retrosynthesis**.  
Unlike traditional systems that repeatedly call deep learning models during search, RRP-Bench precomputes all single-step predictions and stores them in structured tree files — enabling ultra-fast, GPU-free experimentation ⚡.

This repository provides:

- 📦 **Offline retrosynthesis trees** (JSON format)
- 🧠 **MATLAB and Python interfaces** for search algorithms
- 🔍 **14 benchmark molecules** curated from chemical literature
- 🧪 **Standard evaluation** with probabilities & similarity scores
- 🧰 **Example scripts** for both MATLAB and Python
- ♻️ **Extensible framework** for testing new search strategies such as GA, MCTS, BFS, DFS, A*, or custom methods

---

## 🌟 Key Features

### 🔥 1. **Fully Offline Benchmark**
All single-step retrosynthesis predictions are precomputed, including:
- Model probabilities
- SMILES of reactants
- Similarity vectors  
This enables **GPU-free** search and ensures **zero variance** from model inference.

### 🌳 2. **Tree-based Multi-step Search Space**
Each target molecule is expanded into a **k-ary retrosynthesis tree** with:
- Up to 10 branches per node
- Layered structure up to 10 steps
- Built-in probability & similarity scoring

### 🧪 3. **14 Literature-Derived Benchmark Molecules**
| Number | Molecular                           | Description                              |     Route Length    | Encoded Route |
|:-------|-------------------------------------|------------------------------------------|:-------------------:|:--------------|
| RRP1   | Febuxostat                          | Urate-lowering therapy                   | 4                   | [1,1,3]       |
| RRP2   | Salmeterol                          | Long-acting bronchodilator               | 5                   | [4,2,7,1]     |
| RRP3   | Allosteric Activator for GPX4       | Inhibit ferroptosis, neuroprotection     | 6                   | [1,2,3,4,1]   |
| RRP4   | 5-HT6 Receptor Ligand               | Neuro-psychiatric treatment              | 8                   |[1,1,1,1,2,3,2]|
| RRP5   | Rufinamide                          | An antiepileptic drug                    | 5                   | [2,1,3,1]     |
| RRP6   | Drug intermediate                   | Synthetic key intermediates              | 7                   | [1,8,4,2,1,1] |
| RRP7   | Fexinidazole                        | Antitrypanosomal candidate               | 5                   | [1,8,1,1]     |
| RRP8   | Daridorexant                        | Orexin antagonist                        | 6                   | [1,2,1,1,2]   |
| RRP9   | Omaveloxolone                       | Nrf2 activator                           | 5                   | [1,1,1,1,1]   |
| RRP10  | Isavuconazole                       | Triazole antifungals                     | 4                   | [1,2,1]       |
| RRP11  | Betrixaban                          | Oral anticoagulants                      | 5                   | [7,1,1,5]     |
| RRP12  | Baricitinib                         | Anti-arthritis/COVID therapy             | 5                   | [5,2,10,1]    |
| RRP13  | Rimegepant Intermediate Carbamate   | Rimegepant synthetic intermediate        | 6                   | [2,1,1,1,9]   |
| RRP14  | THIQ-6-COOH                         | Protective intermediates                 | 5                   | [1,1,2,1]     |


These cover diverse chemistry, reaction types, and synthesis depths.

### 🧠 4. **Algorithm-Agnostic Evaluation**
You can plug in *any* search or optimization method:
- BFS / DFS  
- MCTS  
- Genetic Algorithms (GA)  
- Random Search  
- Custom evolutionary strategies  
- A*, proof-number search, etc.

### 📚 5. **Reproducible & Extensible**
- Same trees for MATLAB and Python  
- Deterministic offline data  
- Easy to add new molecules or models  
- Clear documentation & examples

---

## 🧰 Quick Start

### 👉 MATLAB

```matlab
Problem = @RRP_1;
Algorithm = {@GA, 1, 20, 1, 20};
PopulationSize = 30;
MaxEvaluations = 1800;

platemo('algorithm', Algorithm, ...
        'problem', Problem, ...
        'N', PopulationSize, ...
        'maxFE', MaxEvaluations);
```

### 👉 Python
```python
import numpy as np
from pymoo.core.problem import Problem
from pymoo.optimize import minimize
from pymoo.algorithms.soo.nonconvex.ga import GA
from pymoo.termination import get_termination
from RRP import RRP, update_generation

problem = RRP("trees/RRP1_tree.json")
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

```

## 🔧 Requirements
**Python**
- Python 3.8+
- RDKit (optional for SMILES handling, rdkit-pypi==2021.3.5)
- NumPy
- pymoo

**MATLAB**
- PlatEMO framework (for evolutionary algorithms)

## 🤝 Contributing
Pull requests and issue reports are welcome!
You can help by:
- Adding new search strategies
- Extending scoring metrics
- Contributing more benchmark molecules
- Improving documentation

## 📜 Citation
If you use RRP-Bench in your research, please cite:
```
<Paper reference will be added here upon publication>
```

## 🧪 Enjoy Fast, Reproducible Retrosynthesis!
RRP-Bench aims to empower researchers across machine learning, chemistry, and optimization to explore multi-step retrosynthesis **without the barrier of heavy GPU inference**.

Happy searching! 🔍⚗️🚀