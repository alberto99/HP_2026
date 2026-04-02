import sys

from analysis import read_trajectory, analyze_mc_trajectory, analyze_paths
from enumeration import enumerate_paths

sequence = sys.argv[1]
trajectory_file = sys.argv[2]

print("Sequence:", sequence)
print("Trajectory file:", trajectory_file)

trajectory, energies = read_trajectory(trajectory_file)
mc_results = analyze_mc_trajectory(trajectory, energies)

print("\nMC results")
print("Frames:", mc_results["n_frames"])
print("Average energy:", mc_results["avg_energy"])
print("Average end2end:", mc_results["avg_end2end"])
print("Sampled macrostates:", mc_results["macrostates"])

# exact comparison
possible_paths = enumerate_paths(sequence)
exact_results = analyze_paths(possible_paths, sequence)

print("\nExact enumeration results")
print("Number of exact paths:", exact_results["n_paths"])
print("Expected energy:", exact_results["expected_energy"])
print("Expected end2end:", exact_results["expected_end2end"])
print("Exact macrostates:", exact_results["macrostates"])
