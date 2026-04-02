from collections import Counter
"""
Analysis routines for HP lattice model.

Includes:
- energy calculation
- partition function
- entropy
- end-to-end distance

These functions are used by both enumeration and MC scripts.
"""

import math

Beta = 10.0 / 6.0

def manhattan(a, b):
    return abs(a[0] - b[0]) + abs(a[1] - b[1])

def hp_contacts(path, sequence, Epsilon=1):
    """
    Returns the HP energy of a path.
    Each nonbonded H-H contact contributes -Epsilon.
    """
    E = 0
    n = len(path)

    for i in range(n):
        for j in range(i + 2, n):
            if sequence[i] == "H" and sequence[j] == "H":
                if manhattan(path[i], path[j]) == 1:
                    E -= Epsilon

    return E

def partition_function(all_paths, sequence, Beta=Beta, Epsilon=1):
    Z = 0
    for path in all_paths:
        Z += math.exp(-Beta * hp_contacts(path, sequence, Epsilon))
    return Z

def probability(path, sequence, Z, Beta=Beta, Epsilon=1):
    return math.exp(-Beta * hp_contacts(path, sequence, Epsilon)) / Z

def cartesian_distance(a, b):
    return math.sqrt((a[0] - b[0])**2 + (a[1] - b[1])**2)

def end_to_end(path):
    first_bead = path[0]
    last_bead = path[-1]
    return cartesian_distance(first_bead, last_bead)

def entropy_term(path, sequence, Z, Beta=Beta, Epsilon=1):
    """
    Returns p ln p for one microstate.
    """
    p = probability(path, sequence, Z, Beta, Epsilon)
    return p * math.log(p)

def entropy_from_definition(expected_energy, Z, Beta=Beta):
    """
    S = beta <E> + ln Z
    """
    return Beta * expected_energy + math.log(Z)

def energies_of_paths(all_paths, sequence, Epsilon=1):
    energies = []
    for path in all_paths:
        energies.append(hp_contacts(path, sequence, Epsilon))
    return energies

def macrostates(all_paths, sequence, Epsilon=1):
    """
    Returns a Counter of energy degeneracies.
    """
    return Counter(energies_of_paths(all_paths, sequence, Epsilon))

def analyze_paths(all_paths, sequence, Beta=Beta, Epsilon=1):
    """
    Run the same analysis from class and return the results in a dictionary.
    """
    Z = partition_function(all_paths, sequence, Beta, Epsilon)

    sum_end2end = 0
    expected_end2end = 0
    expected_energy = 0
    entropy1 = 0
    energies = []

    for path in all_paths:
        e = hp_contacts(path, sequence, Epsilon)
        p = probability(path, sequence, Z, Beta, Epsilon)
        r = end_to_end(path)

        sum_end2end += r
        expected_end2end += p * r
        expected_energy += p * e
        entropy1 -= entropy_term(path, sequence, Z, Beta, Epsilon)
        energies.append(e)

    macro = Counter(energies)

    results = {
        "Z": Z,
        "n_paths": len(all_paths),
        "avg_end2end": sum_end2end / len(all_paths),
        "expected_end2end": expected_end2end,
        "expected_energy": expected_energy,
        "S1": entropy1,
        "S2": entropy_from_definition(expected_energy, Z, Beta),
        "macrostates": macro
    }

    return results

def read_trajectory(filename):
    """
    Read a trajectory written by mc.py.

    Returns
    -------
    trajectory : list of paths
        Each path is a list of (x,y) tuples
    energies : list of float
        Energy at each step
    """
    trajectory = []
    energies = []

    with open(filename, "r") as f:
        for line in f:
            parts = line.strip().split()

            step = int(parts[0])   # not used, but good to read explicitly
            energy = float(parts[1])

            path = []
            for item in parts[2:]:
                x, y = item.split(",")
                path.append((int(x), int(y)))

            trajectory.append(path)
            energies.append(energy)

    return trajectory, energies


def analyze_mc_trajectory(trajectory, energies):
    """
    Compute simple averages from a Monte Carlo trajectory.
    """
    sum_end2end = 0
    for path in trajectory:
        sum_end2end += end_to_end(path)

    avg_end2end = sum_end2end / len(trajectory)
    avg_energy = sum(energies) / len(energies)

    macro = Counter(energies)

    results = {
        "n_frames": len(trajectory),
        "avg_end2end": avg_end2end,
        "avg_energy": avg_energy,
        "macrostates": macro
    }

    return results
