import math

def v2(n: int) -> int:
    """2-adic valuation of n."""
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c

def t_value(n: int) -> int:
    """Compute t = v_2(3n + 1) for odd n."""
    if n % 2 == 0:
        raise ValueError("n must be odd")
    return v2(3 * n + 1)

def chi_squared(cycle: list[int], max_t: int = 10) -> float:
    """Calculates the Chi-squared statistic for a given cycle."""
    # (Same code as before - omitted for brevity)
    observed_frequencies = {}
    for n in cycle:
        t = t_value(n)
        observed_frequencies[t] = observed_frequencies.get(t, 0) + 1

    total_length = len(cycle)
    total_t = sum(t_value(n) for n in cycle)

    expected_frequencies = {}
    normalization_constant = 1.0  # Calculate normalization constant
    for j in range(1, max_t + 1):
        expected_frequencies[j] = (2**(-j)) * normalization_constant

    # Calculate normalization constant to ensure expected frequencies sum to 1
    normalization_constant = total_length
    for j in range(1, max_t + 1):
        expected_frequencies[j] = (2**(-j)) * normalization_constant

    chi2 = 0.0
    for j in range(1, max_t + 1):
        observed = observed_frequencies.get(j, 0)
        expected = expected_frequencies[j]
        if expected > 0:  # Avoid division by zero
            chi2 += ((observed - expected)**2) / expected

    return chi2

def verify_divisibility(cycle: list[int], chi2_value: float) -> bool:
    """
    Verifies if (2^T - 3^L) divides n for a given cycle.

    Args:
        cycle: A list of integers representing the cycle.
        chi2_value: The Chi-squared statistic for the cycle.

    Returns:
        True if (2^T - 3^L) divides n, False otherwise.
    """
    n = cycle[0]  # Take the first element as 'n'
    T = sum(t_value(x) for x in cycle)
    L = len(cycle)
    denominator = (2**T) - (3**L)

    if denominator == 0:
        return False  # Avoid division by zero

    if n % denominator == 0:
        return True
    else:
        return False

# Example Usage:
cycle1 = [47, 71, 107, 161, 121, 91, 137, 103, 155, 233, 351, 211, 317, 475, 713, 425, 637, 953, 569, 853, 1279, 767, 1151, 1727, 1085, 1627]
cycle2 = [1]

chi2_cycle1 = chi_squared(cycle1)
chi2_cycle2 = chi_squared(cycle2)

print(f"Chi-squared for cycle1: {chi2_cycle1}")
print(f"Chi-squared for cycle2: {chi2_cycle2}")

divisible1 = verify_divisibility(cycle1, chi2_cycle1)
divisible2 = verify_divisibility(cycle2, chi2_cycle2)

print(f"Cycle 1 is divisible: {divisible1}")
print(f"Cycle 2 is divisible: {divisible2}")