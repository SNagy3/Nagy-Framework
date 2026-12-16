import math

def next_odd(n):
    """Compute the next odd number in the Collatz sequence."""
    while n % 2 == 0:
        n //= 2
    if n == 1:
        return 1
    n = 3 * n + 1
    while n % 2 == 0:
        n //= 2
    return n

def find_integer_cycles(max_odd):
    """
    Check for non-trivial cycles in the Collatz sequence for odd starting values up to max_odd.
    Uses memoization to avoid redundant checks.
    """
    visited = set()
    cycles = []
    # Memoization dictionary to store results for numbers already known to reach 1
    memo = {}
    
    for start in range(1, max_odd + 1, 2):
        if start in visited:
            continue
        path = []
        current = start
        while current not in path and current not in visited:
            if current in memo:
                # If we know this number leads to 1, break early
                break
            path.append(current)
            visited.add(current)
            current = next_odd(current)
            if current == 1:
                memo.update({n: True for n in path})
                break
        
        if current in path:
            cycle_start = path.index(current)
            cycle = path[cycle_start:]
            if cycle != [1]:
                cycles.append(cycle)
                # Mark all numbers in the cycle as part of a non-trivial cycle
                memo.update({n: False for n in cycle})
            else:
                memo.update({n: True for n in path})
        else:
            # If we broke due to memoization, mark the path as leading to 1
            memo.update({n: True for n in path})
    
    return cycles

# Example usage with a higher bound (but still limited)
max_odd = 10000000
cycles = find_integer_cycles(max_odd)

if cycles:
    print("Found non-trivial cycles:")
    for cycle in cycles:
        print(cycle)
else:
    print(f"No non-trivial cycles found for odd starts up to {max_odd}.")