def next_odd_integer(n):
    """Compute the next odd integer in the Collatz sequence for an odd integer n."""
    # Apply Collatz: 3n+1, then divide by 2 until odd
    n = 3 * n + 1
    while n % 2 == 0:
        n //= 2
    return n

def modular_obstructions_check(modulus):
    """Check for cycles modulo a given modulus."""
    # Consider only odd residues modulo modulus
    residues = list(range(1, modulus, 2))
    next_residues = {}
    for r in residues:
        # Compute next odd integer for r
        next_val = next_odd_integer(r)
        next_val_mod = next_val % modulus
        # Ensure the result is odd modulo modulus
        if next_val_mod % 2 == 0:
            next_val_mod = (next_val_mod + modulus) % modulus  # Adjust to odd?
        next_residues[r] = next_val_mod

    # Build graph: residue -> next residue mod modulus
    graph = {r: next_residues[r] for r in residues}

    # Find cycles in the graph
    visited = set()
    cycles = []
    for r in residues:
        if r in visited:
            continue
        path = []
        current = r
        while current not in path and current not in visited:
            path.append(current)
            visited.add(current)
            current = graph.get(current, 1)  # Default to 1 if not found
            if current is None:
                break
        if current in path:
            cycle_start = path.index(current)
            cycle = path[cycle_start:]
            cycles.append(cycle)
    return cycles

# Example: Check modulo 16
modulus = 16
cycles_mod = modular_obstructions_check(modulus)
print(f"Cycles modulo {modulus}:")
for cycle in cycles_mod:
    print(cycle)