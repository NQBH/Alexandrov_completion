import unittest
from az_topology import CoveringSpace, AlexandrovPoset, IncidenceAlgebra, CechStabilization, SimplicialComplex

class TestAZTopology(unittest.TestCase):
    
    def test_example_1_partition(self):
        # A basic 1D partition (Example 1)
        space = CoveringSpace(3)
        space.add_granule([1, 2])
        space.add_granule([2, 3])

        poset = AlexandrovPoset(space)
        algebra = IncidenceAlgebra(poset)
        
        D_az = algebra.compute_az_obstruction()
        gamma = CechStabilization.compute_gamma(space)
        ppb = SimplicialComplex.check_ppb(space)

        self.assertEqual(D_az, 2)
        self.assertEqual(gamma, 2)
        self.assertTrue(ppb)
        
        # Verify specific Mobius Matrix traces for this poset
        # We know [2] is a sub-class of [1] and [3]
        # In a 3-element line, the Mobius sum should reflect +1 and -1 alternation.
        trace = sum(algebra.mu[i, i] for i in range(algebra.dim))
        self.assertEqual(trace, 3) # mu(x,x) = 1

    def test_example_2_redundant(self):
        # The Redundant Covering (Example 2)
        space = CoveringSpace(4)
        space.add_granule([1, 2])
        space.add_granule([2, 3])
        space.add_granule([3, 4])

        poset = AlexandrovPoset(space)
        algebra = IncidenceAlgebra(poset)
        
        D_az = algebra.compute_az_obstruction()
        gamma = CechStabilization.compute_gamma(space)
        ppb = SimplicialComplex.check_ppb(space)

        self.assertEqual(D_az, 2)
        self.assertEqual(gamma, 3)
        self.assertFalse(ppb) # Fails Quillen's Theorem A precondition

    def test_s1_periodic_ring(self):
        # The structural collapse of S^1 (Periodic Ring n=4)
        space = CoveringSpace(4)
        space.add_granule([1, 2])
        space.add_granule([2, 3])
        space.add_granule([3, 4])
        space.add_granule([4, 1])

        poset = AlexandrovPoset(space)
        algebra = IncidenceAlgebra(poset)
        
        D_az = algebra.compute_az_obstruction()
        gamma = CechStabilization.compute_gamma(space)
        ppb = SimplicialComplex.check_ppb(space)

        self.assertEqual(D_az, 0) # Flattened Sperner antichain yields null tensor
        self.assertEqual(gamma, 2) # n/2 = 4/2 = 2 iterations to stabilize
        self.assertFalse(ppb) # Breaks simplicial equivalence

if __name__ == "__main__":
    unittest.main()
