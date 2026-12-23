"""Formula, neutral mass and approximate charge of a linear peptide."""
import argparse
import json

ATOM = {
    "C": dict(mono=12.0, avg=12.011),
    "H": dict(mono=1.0078250319, avg=1.008),
    "N": dict(mono=14.0030740052, avg=14.007),
    "O": dict(mono=15.9949146221, avg=15.999),
    "S": dict(mono=31.97207069, avg=32.06),
}

# residue (in-chain) formulas: free amino acid minus one water
RESIDUE = {
    "G": dict(C=2, H=3, N=1, O=1), "A": dict(C=3, H=5, N=1, O=1),
    "S": dict(C=3, H=5, N=1, O=2), "P": dict(C=5, H=7, N=1, O=1),
    "V": dict(C=5, H=9, N=1, O=1), "T": dict(C=4, H=7, N=1, O=2),
    "C": dict(C=3, H=5, N=1, O=1, S=1), "L": dict(C=6, H=11, N=1, O=1),
    "I": dict(C=6, H=11, N=1, O=1), "N": dict(C=4, H=6, N=2, O=2),
    "D": dict(C=4, H=5, N=1, O=3), "Q": dict(C=5, H=8, N=2, O=2),
    "K": dict(C=6, H=12, N=2, O=1), "E": dict(C=5, H=7, N=1, O=3),
    "M": dict(C=5, H=9, N=1, O=1, S=1), "H": dict(C=6, H=7, N=3, O=1),
    "F": dict(C=9, H=9, N=1, O=1), "R": dict(C=6, H=12, N=4, O=1),
    "Y": dict(C=9, H=9, N=1, O=2), "W": dict(C=11, H=10, N=2, O=1),
}

# Fixed pKa assumptions for the approximate charge calculation.
PKA = dict(N_term=9.69, C_term=2.34, C=8.33, D=3.86, E=4.25, H=6.00,
           K=10.53, R=12.48, Y=10.07)


def formula(seq: str, amidated: bool) -> dict:
    """Molecular formula of the peptide. Residues plus one water, then the
    terminal state."""
    f = dict(C=0, H=0, N=0, O=0, S=0)
    for aa in seq:
        for el, n in RESIDUE[aa].items():
            f[el] += n
    f["H"] += 2          # the water that closes the chain
    f["O"] += 1
    if amidated:
        # -OH -> -NH2 : lose one O, gain one N and one H
        f["O"] -= 1
        f["N"] += 1
        f["H"] += 1
    return {k: v for k, v in f.items() if v}


def mass_from_formula(f: dict) -> tuple[float, float]:
    mono = sum(ATOM[e]["mono"] * n for e, n in f.items())
    avg = sum(ATOM[e]["avg"] * n for e, n in f.items())
    return mono, avg


def net_charge(seq: str, ph: float, amidated: bool, pka=PKA) -> float:
    """Estimate charge for a free N terminus and the specified C terminus."""
    pos = 1.0 / (1.0 + 10 ** (ph - pka["N_term"]))          # alpha-amino
    neg = 0.0
    if not amidated:
        neg += 1.0 / (1.0 + 10 ** (pka["C_term"] - ph))     # alpha-carboxyl
    for aa in seq:
        if aa in ("K", "R", "H"):
            pos += 1.0 / (1.0 + 10 ** (ph - pka[aa]))
        elif aa in ("D", "E", "C", "Y"):
            neg += 1.0 / (1.0 + 10 ** (pka[aa] - ph))
    return pos - neg



def describe(sequence, amidated, ph):
    sequence = sequence.strip().upper()
    if not sequence or not set(sequence).issubset(RESIDUE):
        raise ValueError("Supply one non-empty sequence of standard amino acids.")
    if not 0.0 <= ph <= 14.0:
        raise ValueError("pH must be between 0 and 14.")
    f = formula(sequence, amidated)
    mono, avg = mass_from_formula(f)
    return {"sequence": sequence, "terminal_amide": amidated, "formula": f,
            "monoisotopic_Da": round(mono, 6), "average_Da": round(avg, 4),
            "pH": ph, "net_charge_e": round(net_charge(sequence, ph, amidated), 6)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sequence", help="One-letter sequence, for example AGD")
    parser.add_argument("--amidated", action="store_true")
    parser.add_argument("--ph", type=float, default=7.4)
    args = parser.parse_args()
    print(json.dumps(describe(args.sequence, args.amidated, args.ph), indent=2))
