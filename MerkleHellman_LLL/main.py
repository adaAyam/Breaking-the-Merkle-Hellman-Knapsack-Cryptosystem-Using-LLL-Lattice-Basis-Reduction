import argparse
import importlib
from fractions import Fraction

import lll_reduction as L


def load_dataset(name):
    module = "random_dataset" if name == "random" else "dataset"
    return importlib.import_module(module).DATASET


def small_lll_demo():
    basis = [[1, 1, 1], [-1, 0, 2], [3, 5, 6]]
    print("=== SMALL LLL DEMO ===")
    print("Initial basis   :", basis)
    textbook_result = L.lll_textbook(basis)
    integer_result = L.lll_reduction(basis, Fraction(3, 4))
    print("Textbook LLL    :", textbook_result)
    print("Integer LLL     :", integer_result)
    print("Is LLL-reduced? :", L.check_lll(integer_result, Fraction(3, 4)))
    print("Norm^2 before   :", [L.squared_norm(v) for v in basis])
    print("Norm^2 after    :", [L.squared_norm(v) for v in integer_result])
    print()


def explain_one(data):
    pub, ct = data["public_key"], data["ciphertext"]
    n = len(pub)
    print(f"=== DATASET #{data['id']} (n = {n} bit, {len(ct)} blocks) ===")
    print("Public key b    :", pub)
    print("Ciphertext      :", ct)
    print(f"Density         : {L.density(pub):.4f}  (CJLOSS works if < 0.9408)")
    print()

    c = ct[0]
    basis = L.build_cjloss_lattice(pub, c)
    print("CJLOSS lattice for the first block (basis rows):")
    for row in basis:
        print("   ", row)
    st = {}
    reduced = L.lll_reduction(basis, stats=st)
    print(f"\nAfter LLL ({st['swaps']} swaps, {st['reductions']} size reductions):")
    for row in reduced:
        mark = "   <-- solution vector (+-1, last column 0)" if (
            row[n] == 0 and all(e in (1, -1) for e in row[:n])) else ""
        print("   ", row, mark)
    x = L.attack_block(pub, c)
    print("\nBits of the first block (attack) :", x)
    print("Check sum x_i*b_i == c ?         :", x is not None and L.dot(x, pub) == c)
    print("\nLegitimate decryption (private key):",
          repr(L.legitimate_decrypt(ct, data["private_key"], data["length"])))
    print()


def main():
    ap = argparse.ArgumentParser(description="Breaking Merkle-Hellman with LLL")
    ap.add_argument("--id", type=int, help="run only the dataset with this id (explanation mode)")
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--end", type=int, default=10 ** 9)
    ap.add_argument("--repeat", type=int, default=1, help="number of repetitions per dataset")
    ap.add_argument("--demo", action="store_true", help="show a small LLL demo")
    ap.add_argument("--dataset", choices=["random", "fixed"], default="random",
                    help="random = random_dataset.py, fixed = dataset.py")
    args = ap.parse_args()
    DATASET = load_dataset(args.dataset)

    if args.demo:
        small_lll_demo()

    if args.id is not None:
        data = next(d for d in DATASET if d["id"] == args.id)
        explain_one(data)
        selected = [data]
    else:
        selected = [d for d in DATASET if args.start <= d["id"] <= args.end]

    print("=== LLL ATTACK TRIALS ===")
    results = []
    trial_no = 0
    for data in selected:
        for _ in range(args.repeat):
            trial_no += 1
            results.append(L.print_decryption_time(data, trial_no))

    total = sum(r["time"] for r in results)
    successes = sum(r["success"] for r in results)
    print("\n=== SUMMARY ===")
    print(f"Number of trials : {len(results)}")
    print(f"Successful       : {successes} ({100 * successes / len(results):.1f}%)")
    print(f"Total time       : {total:.4f} s")
    print(f"Average          : {total / len(results):.4f} s/trial")
    fastest = min(results, key=lambda r: r["time"])
    slowest = max(results, key=lambda r: r["time"])
    print(f"Fastest          : trial {fastest['trial']} "
          f"(dataset #{fastest['id']}, {fastest['time']:.4f} s)")
    print(f"Slowest          : trial {slowest['trial']} "
          f"(dataset #{slowest['id']}, {slowest['time']:.4f} s)")

    print("\nAverage time per block size n:")
    print("   n |    trials |      time/trial | time/block")
    for n in sorted({r["n"] for r in results}):
        group = [r for r in results if r["n"] == n]
        t = sum(r["time"] for r in group)
        blocks = sum(r["blocks"] for r in group)
        print(f"  {n:2d} | {len(group):9d} | {t / len(group):13.4f} s | {t / blocks:8.4f} s")


if __name__ == "__main__":
    main()
