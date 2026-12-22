import argparse
import time

import lll_reduction as L
from main import load_dataset


def manual_subset_sum(public_key, c):
    n = len(public_key)
    x = [0] * n
    total = 0
    if total == c:
        return x, 1
    for i in range(1, 2 ** n):
        j = (i & -i).bit_length() - 1
        if x[j]:
            x[j] = 0
            total -= public_key[j]
        else:
            x[j] = 1
            total += public_key[j]
        if total == c:
            return list(x), i + 1
    return None, 2 ** n


def break_message_manual(public_key, ciphertext, char_length):
    bits, total, failed = [], 0, 0
    for c in ciphertext:
        x, tried = manual_subset_sum(public_key, c)
        total += tried
        if x is None:
            failed += 1
            x = [0] * len(public_key)
        bits.extend(x)
    return L.bits_to_text(bits, char_length), total, failed


def print_manual_time(data, trial_no, show=True):
    start = time.perf_counter()
    result, tried, failed = break_message_manual(data["public_key"], data["ciphertext"],
                                                 data["length"])
    elapsed = time.perf_counter() - start
    success = result == data["plaintext"] and failed == 0
    summary = {"trial": trial_no, "id": data["id"], "n": data["n"],
               "blocks": len(data["ciphertext"]), "time": elapsed, "tried": tried,
               "result": result, "success": success}
    if show:
        print(f"Trial {trial_no:3d} | dataset #{data['id']:3d} | n={data['n']:2d} bit | {summary['blocks']:2d} blocks | "
              f"subsets tried: {tried:>12,} | time: {elapsed:9.4f} s | "
              f"{'SUCCESS' if success else 'FAILED':8s} | {result!r}")
    return summary


def main():
    ap = argparse.ArgumentParser(description="Subset sum brute force (2^n possibilities)")
    ap.add_argument("--id", type=int, help="run only the dataset with this id")
    ap.add_argument("--max-n", type=int, default=24,
                    help="datasets with a larger n only get a time estimate (default 24)")
    ap.add_argument("--dataset", choices=["random", "fixed"], default="random",
                    help="random = random_dataset.py, fixed = dataset.py")
    args = ap.parse_args()
    DATASET = load_dataset(args.dataset)

    selected = [d for d in DATASET if args.id is None or d["id"] == args.id]
    run = [d for d in selected if d["n"] <= args.max_n]
    skipped = [d for d in selected if d["n"] > args.max_n]

    print("=== BRUTE FORCE (MANUAL) TRIALS ===")
    results = [print_manual_time(d, k) for k, d in enumerate(run, start=1)]

    if results:
        total_time = sum(r["time"] for r in results)
        total_tried = sum(r["tried"] for r in results)
        rate = total_tried / total_time if total_time > 0 else float("inf")
        successes = sum(r["success"] for r in results)
        print("\n=== SUMMARY ===")
        print(f"Run              : {len(results)} datasets, {successes} successful")
        print(f"Total time       : {total_time:.4f} s")
        print(f"Speed            : {rate:,.0f} subsets/s")
        print("\nAverage per block size n:")
        print("   n |    trials |      time/trial | subsets tried/block")
        for n in sorted({r["n"] for r in results}):
            g = [r for r in results if r["n"] == n]
            t = sum(r["time"] for r in g)
            blocks = sum(r["blocks"] for r in g)
            print(f"  {n:2d} | {len(g):9d} | {t / len(g):13.4f} s | "
                  f"{sum(r['tried'] for r in g) / blocks:>19,.0f}")
    else:
        rate = 3_000_000

    if skipped:
        print(f"\nDatasets with n > {args.max_n} were NOT run ({len(skipped)} datasets).")
        print("Worst-case time estimate per block (2^n subsets) at the speed above:")
        for n in sorted({d["n"] for d in skipped}):
            seconds = 2 ** n / rate
            print(f"  n={n:2d}: 2^{n} = {2 ** n:,} subsets  ->  ~{format_duration(seconds)}")


def format_duration(seconds):
    for unit, s in (("years", 31_557_600), ("days", 86_400), ("hours", 3_600), ("minutes", 60)):
        if seconds >= s:
            return f"{seconds / s:,.1f} {unit}"
    return f"{seconds:.2f} seconds"


if __name__ == "__main__":
    main()
