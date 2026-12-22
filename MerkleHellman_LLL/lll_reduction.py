from fractions import Fraction
import math
import random
import time


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def subtract_multiple(u, v, k):
    return [a - k * b for a, b in zip(u, v)]


def squared_norm(v):
    return dot(v, v)


def generate_keys(n, rng=None):
    rng = rng or random.Random()
    w = []
    total = 0
    for i in range(1, n + 1):
        low = (2 ** (i - 1) - 1) * 2 ** n + 1
        high = 2 ** (i - 1) * 2 ** n
        wi = rng.randint(low, high)
        if wi <= total:
            wi = total + 1
        w.append(wi)
        total += wi
    q = rng.randint(total + 1, 2 * total)
    while True:
        r = rng.randint(2, q - 2)
        if math.gcd(r, q) == 1:
            break
    b = [(r * wi) % q for wi in w]
    return {"w": w, "q": q, "r": r}, b


def text_to_bits(message):
    bits = []
    for byte in message.encode("latin-1"):
        bits.extend((byte >> (7 - k)) & 1 for k in range(8))
    return bits


def bits_to_text(bits, char_length):
    result = bytearray()
    for i in range(0, char_length * 8, 8):
        value = 0
        for k in bits[i:i + 8]:
            value = (value << 1) | k
        result.append(value)
    return result.decode("latin-1")


def encrypt(message, public_key):
    n = len(public_key)
    bits = text_to_bits(message)
    if len(bits) % n:
        bits += [0] * (n - len(bits) % n)
    return [dot(bits[i:i + n], public_key) for i in range(0, len(bits), n)]


def legitimate_decrypt(ciphertext, private_key, char_length):
    w, q, r = private_key["w"], private_key["q"], private_key["r"]
    r_inv = pow(r, -1, q)
    bits = []
    for c in ciphertext:
        rest = (c * r_inv) % q
        x = [0] * len(w)
        for i in range(len(w) - 1, -1, -1):
            if w[i] <= rest:
                x[i] = 1
                rest -= w[i]
        bits.extend(x)
    return bits_to_text(bits, char_length)


def density(public_key):
    return len(public_key) / math.log2(max(public_key))


def gram_schmidt(basis):
    n = len(basis)
    B_star = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        v = [Fraction(x) for x in basis[i]]
        for j in range(i):
            mu[i][j] = dot(basis[i], B_star[j]) / dot(B_star[j], B_star[j])
            v = subtract_multiple(v, B_star[j], mu[i][j])
        B_star.append(v)
    return B_star, mu


def lll_textbook(basis, delta=Fraction(3, 4)):
    b = [list(v) for v in basis]
    n = len(b)
    B_star, mu = gram_schmidt(b)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q != 0:
                b[k] = subtract_multiple(b[k], b[j], q)
                B_star, mu = gram_schmidt(b)
        if dot(B_star[k], B_star[k]) >= (delta - mu[k][k - 1] ** 2) * dot(B_star[k - 1], B_star[k - 1]):
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            B_star, mu = gram_schmidt(b)
            k = max(k - 1, 1)
    return b


def lll_reduction(basis, delta=Fraction(99, 100), stats=None):
    b = [list(map(int, v)) for v in basis]
    n = len(b)
    if n <= 1:
        return b
    num, den = delta.numerator, delta.denominator

    d = [0] * (n + 1)
    d[0] = 1
    lam = [[0] * n for _ in range(n)]
    swap_count = 0
    reduction_count = 0

    def red(k, l):
        nonlocal reduction_count
        if 2 * abs(lam[k][l]) > d[l + 1]:
            q = (2 * lam[k][l] + d[l + 1]) // (2 * d[l + 1])
            b[k] = subtract_multiple(b[k], b[l], q)
            lam[k][l] -= q * d[l + 1]
            for i in range(l):
                lam[k][i] -= q * lam[l][i]
            reduction_count += 1

    def swap(k, kmax):
        nonlocal swap_count
        b[k], b[k - 1] = b[k - 1], b[k]
        for j in range(k - 1):
            lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
        lmb = lam[k][k - 1]
        B = (d[k - 1] * d[k + 1] + lmb * lmb) // d[k]
        for i in range(k + 1, kmax + 1):
            t = lam[i][k]
            lam[i][k] = (d[k + 1] * lam[i][k - 1] - lmb * t) // d[k]
            lam[i][k - 1] = (B * t + lmb * lam[i][k]) // d[k + 1]
        d[k] = B
        swap_count += 1

    d[1] = dot(b[0], b[0])
    k, kmax = 1, 0
    while k < n:
        if k > kmax:
            kmax = k
            for j in range(k + 1):
                u = dot(b[k], b[j])
                for i in range(j):
                    u = (d[i + 1] * u - lam[k][i] * lam[j][i]) // d[i]
                if j < k:
                    lam[k][j] = u
                else:
                    d[k + 1] = u
                    if u == 0:
                        raise ValueError("Basis vectors are not linearly independent.")
        red(k, k - 1)
        if den * d[k + 1] * d[k - 1] < num * d[k] * d[k] - den * lam[k][k - 1] ** 2:
            swap(k, kmax)
            k = max(1, k - 1)
        else:
            for l in range(k - 2, -1, -1):
                red(k, l)
            k += 1

    if stats is not None:
        stats["swaps"] = swap_count
        stats["reductions"] = reduction_count
    return b


def check_lll(basis, delta=Fraction(99, 100)):
    B_star, mu = gram_schmidt(basis)
    n = len(basis)
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Fraction(1, 2):
                return False
    for k in range(1, n):
        if dot(B_star[k], B_star[k]) < (delta - mu[k][k - 1] ** 2) * dot(B_star[k - 1], B_star[k - 1]):
            return False
    return True


def build_cjloss_lattice(public_key, c):
    n = len(public_key)
    N = math.isqrt(n) + 1
    basis = []
    for i in range(n):
        row = [0] * (n + 1)
        row[i] = 2
        row[n] = N * public_key[i]
        basis.append(row)
    basis.append([1] * n + [N * c])
    return basis


def build_lo_lattice(public_key, c):
    n = len(public_key)
    N = math.isqrt(n) + 1
    basis = []
    for i in range(n):
        row = [0] * (n + 1)
        row[i] = 1
        row[n] = N * public_key[i]
        basis.append(row)
    basis.append([0] * n + [-N * c])
    return basis


def _find_solution(reduced_basis, public_key, c, kind):
    n = len(public_key)
    candidate_vectors = list(reduced_basis)
    m = len(reduced_basis)
    for i in range(m):
        for j in range(i + 1, m):
            u, w = reduced_basis[i], reduced_basis[j]
            candidate_vectors.append([a + b for a, b in zip(u, w)])
            candidate_vectors.append([a - b for a, b in zip(u, w)])
    for v in candidate_vectors:
        if v[n] != 0:
            continue
        candidates = []
        if kind == "cjloss" and all(e in (1, -1) for e in v[:n]):
            candidates = [[(e + 1) // 2 for e in v[:n]], [(1 - e) // 2 for e in v[:n]]]
        elif kind == "lo":
            if all(e in (0, 1) for e in v[:n]):
                candidates = [list(v[:n])]
            elif all(e in (0, -1) for e in v[:n]):
                candidates = [[-e for e in v[:n]]]
        for x in candidates:
            if dot(x, public_key) == c:
                return x
    return None


def attack_block(public_key, c, delta=Fraction(99, 100), stats=None, max_shuffles=10):
    n = len(public_key)
    if stats is not None:
        stats.update(swaps=0, reductions=0, lattice=None, retries=0)
    if c == 0:
        return [0] * n
    if c == sum(public_key):
        return [1] * n

    rng = random.Random(c)
    order = list(range(n))
    for retry in range(max_shuffles + 1):
        if retry > 0:
            rng.shuffle(order)
        b_perm = [public_key[i] for i in order]
        for kind, builder in (("cjloss", build_cjloss_lattice), ("lo", build_lo_lattice)):
            st = {}
            reduced = lll_reduction(builder(b_perm, c), delta, st)
            if stats is not None:
                stats["swaps"] += st["swaps"]
                stats["reductions"] += st["reductions"]
            x_perm = _find_solution(reduced, b_perm, c, kind)
            if x_perm is not None:
                x = [0] * n
                for position, i in enumerate(order):
                    x[i] = x_perm[position]
                if stats is not None:
                    stats["lattice"] = kind
                    stats["retries"] = retry
                return x
    return None


def break_message(public_key, ciphertext, char_length, delta=Fraction(99, 100)):
    bits = []
    info = {"failed_blocks": 0, "swaps": 0, "reductions": 0, "retries": 0}
    for c in ciphertext:
        st = {}
        x = attack_block(public_key, c, delta, st)
        info["swaps"] += st["swaps"]
        info["reductions"] += st["reductions"]
        info["retries"] += st["retries"]
        if x is None:
            info["failed_blocks"] += 1
            x = [0] * len(public_key)
        bits.extend(x)
    return bits_to_text(bits, char_length), info


def print_decryption_time(data, trial_no, delta=Fraction(99, 100), show=True):
    start = time.perf_counter()
    result, info = break_message(data["public_key"], data["ciphertext"],
                                 data["length"], delta)
    elapsed = time.perf_counter() - start

    success = (result == data["plaintext"]) and info["failed_blocks"] == 0
    summary = {
        "trial": trial_no,
        "id": data["id"],
        "n": len(data["public_key"]),
        "blocks": len(data["ciphertext"]),
        "density": density(data["public_key"]),
        "time": elapsed,
        "result": result,
        "success": success,
        **info,
    }
    if show:
        status = "SUCCESS" if success else "FAILED"
        print(f"Trial {trial_no:3d} | n={summary['n']:2d} bit | "
              f"{summary['blocks']:2d} blocks | d={summary['density']:.3f} | "
              f"decryption time: {elapsed:8.4f} s | LLL retries: {info['retries']:2d} | "
              f"{status:8s} | {result!r}")
    return summary
