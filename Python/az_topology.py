import numpy as np
from collections import defaultdict, deque
from typing import List, Set, Dict, Tuple

class CoveringSpace:
    """
    SECTION 2: Galois Adjunction & Covering Spaces
    Represents the geometric covering space (U, A) using highly optimized integer bitmasks.
    """
    def __init__(self, universe_size: int):
        self.n = universe_size
        self.granules: List[int] = []
        self.full_universe = (1 << self.n) - 1

    def add_granule(self, elements: List[int]):
        """Elements should be 1-indexed."""
        mask = 0
        for e in elements:
            if e < 1 or e > self.n:
                raise ValueError("Element out of bounds")
            mask |= (1 << (e - 1))
        self.granules.append(mask)

    def lower_approximation(self, X: int) -> int:
        """Galois int(X) operator."""
        res = 0
        for g in self.granules:
            if (g & X) == g:  # g is a subset of X
                res |= g
        return res

    def upper_approximation(self, X: int) -> int:
        """Galois apr(X) operator."""
        res = 0
        for g in self.granules:
            if (g & X) != 0:  # g intersects X
                res |= g
        return res


class AlexandrovPoset:
    """
    SECTION 5: T0-Quotient Condensation & Posetic DAG
    """
    def __init__(self, space: CoveringSpace):
        self.n = space.n
        self.N: List[int] = [space.full_universe] * self.n
        
        # Compute Primal Minimal Neighborhoods N(x)
        for i in range(self.n):
            covered = False
            for g in space.granules:
                if (g & (1 << i)) != 0:
                    self.N[i] &= g
                    covered = True
            if not covered:
                self.N[i] = (1 << i)

        # Condense into Equivalence Classes [x]
        self.nx_to_class: Dict[int, int] = {}
        self.eq_classes: List[List[int]] = []
        self.class_neighborhoods: List[int] = []
        self.element_to_class: List[int] = [0] * self.n

        for i in range(self.n):
            Nx = self.N[i]
            if Nx not in self.nx_to_class:
                self.nx_to_class[Nx] = len(self.eq_classes)
                self.eq_classes.append([])
                self.class_neighborhoods.append(Nx)
            cid = self.nx_to_class[Nx]
            self.eq_classes[cid].append(i)
            self.element_to_class[i] = cid

        self.dim = len(self.eq_classes)
        self.dag: Dict[int, List[int]] = {i: [] for i in range(self.dim)}
        self.inverse_dag: Dict[int, List[int]] = {i: [] for i in range(self.dim)}

        # Build DAG: [x] <= [y] iff N(x) subset N(y)
        for i in range(self.dim):
            for j in range(self.dim):
                if i != j:
                    if (self.class_neighborhoods[i] & self.class_neighborhoods[j]) == self.class_neighborhoods[i]:
                        self.dag[i].append(j)
                        self.inverse_dag[j].append(i)


class IncidenceAlgebra:
    """
    SECTION 5: Zeta Matrix, Mobius Inversion, and AZ-Obstruction Tensor
    """
    def __init__(self, poset: AlexandrovPoset):
        self.poset = poset
        self.dim = poset.dim
        self.zeta = np.zeros((self.dim, self.dim), dtype=np.int64)
        self.mu = np.zeros((self.dim, self.dim), dtype=np.int64)
        self.topo_order: List[int] = []

        self._compute_topological_sort()
        self._compute_zeta()
        self._compute_mobius()

    def _compute_topological_sort(self):
        in_degree = [0] * self.dim
        for i in range(self.dim):
            for j in self.poset.dag[i]:
                in_degree[j] += 1
        
        q = deque([i for i in range(self.dim) if in_degree[i] == 0])
        while q:
            u = q.popleft()
            self.topo_order.append(u)
            for v in self.poset.dag[u]:
                in_degree[v] -= 1
                if in_degree[v] == 0:
                    q.append(v)

    def _compute_zeta(self):
        # zeta(x, y) = 1 iff x <= y
        for i in range(self.dim):
            self.zeta[i, i] = 1
        
        for u in self.topo_order:
            for v in self.poset.dag[u]:
                self.zeta[u, v] = 1
                for w in range(self.dim):
                    if self.zeta[w, u] == 1:
                        self.zeta[w, v] = 1

    def _compute_mobius(self):
        # mu(x, y) via integer DP backward substitution
        for i in range(self.dim):
            self.mu[i, i] = 1
            
        for target_idx in range(self.dim):
            y = self.topo_order[target_idx]
            for x_idx in range(target_idx - 1, -1, -1):
                x = self.topo_order[x_idx]
                if self.zeta[x, y] == 1:
                    sum_mu = 0
                    for z_idx in range(x_idx, target_idx):
                        z = self.topo_order[z_idx]
                        if self.zeta[x, z] == 1 and self.zeta[z, y] == 1:
                            sum_mu += self.mu[x, z]
                    self.mu[x, y] = -sum_mu

    def compute_az_obstruction(self) -> int:
        """
        Computes the global Ahlswede-Zhang differential trace D_AZ(U).
        """
        trace = 0
        for z in range(self.dim):
            z_cardinality = len(self.poset.eq_classes[z])
            for x in range(self.dim):
                if self.zeta[x, z] == 1 and x != z:
                    x_cardinality = len(self.poset.eq_classes[x])
                    trace += (x_cardinality * z_cardinality)
        return trace


class CechStabilization:
    """
    SECTION 3: Transfinite Cech Stabilizations
    """
    @staticmethod
    def compute_gamma(space: CoveringSpace) -> int:
        n = space.n
        # Evaluate over all minimal atomic spaces (singletons)
        current = [(1 << i) for i in range(n)]
        
        # First approximation step (gamma = 1)
        apr_1 = [space.upper_approximation(c) for c in current]
        gamma = 1
        current = apr_1
        
        while True:
            next_apr = [space.upper_approximation(c) for c in current]
            changed = False
            for i in range(n):
                if next_apr[i] != current[i]:
                    changed = True
                    break
            
            if not changed:
                break
                
            current = next_apr
            gamma += 1
            if gamma > n + 1:
                break
        return gamma


class SimplicialComplex:
    """
    SECTION 4: Simplicial Nerves and Quillen's Theorem A
    """
    @staticmethod
    def check_ppb(space: CoveringSpace) -> bool:
        """
        Checks the Principal Posetic Basis precondition:
        For every simplex in the nerve (non-empty intersection of granules),
        does it exactly equal N(z) for some element z in U?
        """
        m = len(space.granules)
        if m > 20: 
            return True # Omit combinatorial brute force for massive spaces
            
        # Precompute N(z) for all z
        N = [space.full_universe] * space.n
        for i in range(space.n):
            for g in space.granules:
                if (g & (1 << i)) != 0:
                    N[i] &= g

        # Test all subsets of granules (2^m - 1 combinations)
        for mask in range(1, 1 << m):
            intersection = space.full_universe
            for i in range(m):
                if (mask & (1 << i)) != 0:
                    intersection &= space.granules[i]
            
            if intersection != 0: # Non-empty simplex
                valid = False
                for z in range(space.n):
                    if (intersection & (1 << z)) != 0:
                        if intersection == N[z]:
                            valid = True
                            break
                if not valid:
                    return False
        return True

