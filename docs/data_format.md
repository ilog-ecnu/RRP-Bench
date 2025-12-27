## RRP-Bench Tree File Format Specification

This document describes the standardized JSON structure used to store offline retrosynthetic search trees in **RRP-Bench**. Each tree file corresponds to a single benchmark molecule and is shared by the Python and MATLAB interfaces. Put the 14 unzip tree files in the folder `RRP-Bench/trees` before using.

### Overall File Structure

A tree file uses the following top-level JSON schema:
```json
{
  "metadata": {
    "k": <int>,
    "total_nodes": <int>,
    "max_layer": <int>,
    "starting_materials": [<string>, ...]
  },
  "tree_data": [
    [<product_smiles>, <probability>, <similarity_vector>],
    ...
  ]
}
```

Example:
```json
{
  "metadata": {
    "k": 10,
    "total_nodes": 1111,
    "max_layer": 4,
    "starting_materials": ["CC(C)COc1ccc(Br)cc1C#N"]
  },
  "tree_data": [
    ["CC1=C(C(=O)O)SC(...", 1.0, 1.0],
    ["CCOC(=O)c1sc(...", 0.11286, [0.61538]],
    ...
  ]
}
```
### Metadata Fields
| Field                | Type         | Description                                                                                                                                              |
| -------------------- | ------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `k`                  | integer      | Branching factor of the tree. Each node has up to *k* candidate precursor sets predicted by the single-step model.                                       |
| `total_nodes`        | integer      | Total number of nodes stored in `tree_data`.                                                                                                             |
| `max_layer`          | integer      | Depth of the retrosynthetic tree (root layer = 1). A route length equals `max_layer`.                                                                    |
| `starting_materials` | string array | List of SMILES strings representing commercially available building-block starting materials. Leaf nodes matching these strings terminate a valid route. |

### Tree Data Representation

The retrosynthetic tree is stored as a **flattened k-ary list**, indexed level-by-level.

#### Node Format

Each entry in tree_data has the form:
```css
[ smiles_string, reaction_probability, similarity_vector ]
```
Where:
| Element     | Type                 | Meaning                                                                                            |
| ----------- | -------------------- | -------------------------------------------------------------------------------------------------- |
| SMILES      | string               | The molecule generated at this node (reactant after a retrosynthetic step).                        |
| Probability | float                | Model-predicted reaction likelihood for this precursor set.                                        |
| Similarity  | float or float array | Structural similarity values between the predicted reactants and known starting-material patterns. |


Notes:

- For single-reactant routes, similarity may be a single number.

- For multi-reactant outputs (e.g., A.B), similarity is grouped accordingly.

#### Tree Indexing Scheme

Nodes are stored in breadth-first order.

**Root node index**: 1

For a node at layer L with offset o (0-based), children in layer L+1 start at:

$$
\text{child\_start} = \frac{k^L - 1}{k - 1} + o \cdot k
$$

Python (`tree_model.py`) and MATLAB (`TreeUtils.m`) utilities compute child indices automatically.

#### Interpretation of Probability and Similarity
**Probability**
- Raw model confidence ∈ [0, 1]
- Used in route evaluation (e.g., summed or averaged log-probabilities)

**Similarity Vector**
- Measures structural closeness to building block patterns
- Grouped by reactant fragments
- Downstream evaluation uses the groupwise maxima (TreeUtils handles this)

### Example Node Explanation

Example:
```json
[
  "CC(C)COc1ccc(B(O)O)cc1C#N.CCOC(=O)c1sc(Cl)nc1C",
  0.11568065454209878,
  [0.7901234567901234, 0.2]
]
```

Interpretation:
- Two reactants separated by "."
- Probability ≈ 0.116
- Similarity groups:
    - First reactant → 0.79
    - Second reactant → 0.20

### Usage Notes
- The tree is fully offline: no model inference is required during search.
- Format is algorithm-agnostic: BFS, DFS, MCTS, GA, and random search all use the same tree.
- JSON structure guarantees:
    - fast indexing
    - reproducibility
    - compatibility with both MATLAB & Python interfaces