import math

def continued_fraction(x, depth):
    """Compute the continued fraction expansion of x to a given depth."""
    cf = []
    for _ in range(depth):
        integer_part = int(x)
        cf.append(integer_part)
        x -= integer_part
        if x == 0:
            break
        x = 1 / x
    return cf

def compute_convergents(cf):
    """Compute the convergents from a continued fraction expansion."""
    numerators = [0, 1]
    denominators = [1, 0]
    convergents_list = []
    for a in cf:
        n = a * numerators[-1] + numerators[-2]
        d = a * denominators[-1] + denominators[-2]
        numerators.append(n)
        denominators.append(d)
        convergents_list.append((n, d))
    return convergents_list

# Compute log2(3)
log23 = math.log2(3)
depth = 20  # Increase depth for more terms
cf = continued_fraction(log23, depth)
convergents_list = compute_convergents(cf)

print("Continued fraction expansion of log2(3):", cf)
print("Convergents (p/q):")
for p, q in convergents_list:
    print(f"{p}/{q} ≈ {p/q:.6f} (error = {abs(p/q - log23):.6f})")