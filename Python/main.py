import sys
from az_topology import CoveringSpace, AlexandrovPoset, IncidenceAlgebra, CechStabilization, SimplicialComplex

def run_example_1():
    print("--- Example 1: Basic running example (n = 3) ---")
    space = CoveringSpace(3)
    space.add_granule([1, 2])
    space.add_granule([2, 3])

    poset = AlexandrovPoset(space)
    algebra = IncidenceAlgebra(poset)
    
    D_az = algebra.compute_az_obstruction()
    gamma = CechStabilization.compute_gamma(space)
    ppb = SimplicialComplex.check_ppb(space)

    print(f"AZ-Obstruction Trace (D_az): {D_az}")
    print(f"Cech Stabilization (gamma): {gamma}")
    print(f"Principal Posetic Basis (PPB): {'Satisfied' if ppb else 'Failed'}")
    print("\nMobius Inversion Matrix mu(x,y):")
    print(algebra.mu)
    print("\n")

def run_example_2():
    print("--- Example 2: Extended running example (n = 4) ---")
    space = CoveringSpace(4)
    space.add_granule([1, 2])
    space.add_granule([2, 3])
    space.add_granule([3, 4])

    poset = AlexandrovPoset(space)
    algebra = IncidenceAlgebra(poset)
    
    D_az = algebra.compute_az_obstruction()
    gamma = CechStabilization.compute_gamma(space)
    ppb = SimplicialComplex.check_ppb(space)

    print(f"AZ-Obstruction Trace (D_az): {D_az}")
    print(f"Cech Stabilization (gamma): {gamma}")
    print(f"Principal Posetic Basis (PPB): {'Satisfied' if ppb else 'Failed'}")
    print("\nMobius Inversion Matrix mu(x,y):")
    print(algebra.mu)
    print("\n")

def run_example_3():
    print("--- Example 3: S^1 Periodic Ring (n = 4) ---")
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

    print(f"AZ-Obstruction Trace (D_az): {D_az}")
    print(f"Cech Stabilization (gamma): {gamma}")
    print(f"Principal Posetic Basis (PPB): {'Satisfied' if ppb else 'Failed'}")
    
    if D_az == 0 and gamma == 2 and not ppb:
        print("[SUCCESS] Mathematical predictions for periodic S^1 flawlessly confirmed.")
    else:
        print("[FAILURE] Expected D_az = 0, gamma = 2, PPB=Failed.")
    print("\n")

if __name__ == "__main__":
    print("==================================================")
    print("   AZ-Obstruction Topology Computational Engine   ")
    print("               (Python / ML Native)               ")
    print("==================================================\n")
    
    run_example_1()
    run_example_2()
    run_example_3()
