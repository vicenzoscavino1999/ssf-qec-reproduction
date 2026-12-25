"""One-round postselection on the two distance-six HGP codes (QST, Sec. 6.2).

python -B verify_postselection.py [ROOT] [--recount] [--score] [--output FILE]
ROOT defaults to the folder containing this script. The original release 5
inputs also work. The default uses the weight histograms below, the stored
flag and discard certificates, and 576 Lee decisions per noise point.
--score recomputes these decisions with the pinned BP+LSD dependencies.
--recount rebuilds the histograms in a temporary directory with the
release's C++17 SSF engine (Visual Studio x64 on Windows, c++ elsewhere).
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
from collections import Counter
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, comb, prod
from pathlib import Path
from runpy import run_path

# n: silent triples by input weight, all four-data inputs below seven
# by weight, silent four-data inputs below seven by weight. All have D=0.
HIST = {
    225: ({9: 36}, {2: 1296, 4: 1998, 5: 7776, 6: 119016}, {4: 324, 6: 432}),
    900: ({9: 144}, {2: 3744, 4: 9360, 5: 25920, 6: 1654632}, {4: 864, 6: 912}),
}
CENSUS = r"""
#define main original_main
#include "engine.cpp"
#undef main
Word add(const Word& x, const Word& y) {
    Word s;
    for (int j=0; j<7; ++j) s.v[j] = x.v[j] ^ y.v[j];
    return s;
}
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    Engine g(argv[1]);
    U triples[17]{}, low[17]{}, survivors[17]{}, n3=0, n4=0;
    for(int i=0; i<g.n; ++i) for(int j=i+1; j<g.n; ++j) {
        const Word pair = add(g.data[i].w, g.data[j].w);
        for(int k=j+1; k<g.n; ++k) {
            int e[4]={i,j,k,0};
            const Word s=add(pair,g.data[k].w);
            ++n3;
            if (g.run(e,3,nullptr,0)) ++triples[s.size()];
            for (int l=k+1; l<g.n; ++l) {
                ++n4;
                const int h=add(s,g.data[l].w).size();
                if (h>=7) continue;
                ++low[h];
                e[3]=l;
                if (g.run(e,4,nullptr,0)) ++survivors[h];
            }
        }
    }
    std::cout << n3 << " " << n4 << "\n";
    for(int h=0;h<=16;++h)
        std::cout << h << " " << triples[h] << " " << low[h] << " " << survivors[h] << "\n";
}
"""


def recount(repo):
    sectors = repo / "sectores"
    build = run_path(str(sectors / "modelo.py"))["build"]
    with tempfile.TemporaryDirectory(prefix="ssf_joint_") as tmp:
        work = Path(tmp)
        shutil.copyfile(sectors / "censo.cpp", work / "engine.cpp")
        (work / "censo.cpp").write_text(CENSUS, encoding="ascii")
        if os.name == "nt":
            script = work / "compilar.cmd"
            shutil.copyfile(sectors / "compilar.cmd", script)
            subprocess.run([os.environ.get("COMSPEC", "cmd.exe"), "/d", "/c", str(script)],
                           cwd=work, check=True)
            binary = work / "censo.exe"
        else:
            subprocess.run(["c++", "-std=c++17", "-O3", "censo.cpp", "-o", "censo"],
                           cwd=work, check=True)
            binary = work / "censo"
        for sheets, n in enumerate(HIST, 1):
            model = work / "model.bin"
            geo = build(sheets, model)
            assert geo["qubits"] == n and geo["min_classical_distance"] == 6
            out = subprocess.check_output([str(binary), str(model)], cwd=work, text=True)
            totals, *rows = [list(map(int, s.split())) for s in out.splitlines()]
            assert totals == [comb(n, k) for k in (3, 4)]
            hist = tuple({v[0]: v[j] for v in rows if v[j]} for j in (1, 2, 3))
            assert hist == HIST[n], (n, hist)
            print(n, "verified histograms", hist, flush=True)


def load(path):
    return json.loads(path.read_bytes())


def out(x, upper=True):
    with localcontext() as ctx:
        ctx.prec = 9
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return format(Decimal(x.numerator) / Decimal(x.denominator), "E")


def combined(n, pstar, a, h):
    # A is the SSF flag, H the seven-check discard. a,h are upper probabilities.
    _, low, survivors = HIST[n]
    n4, b4 = sum(low.values()), sum(survivors.values())
    assert 0 < a+h < 1
    return (b4*pstar**4 + (n-4)*n4*pstar**5 + comb(n, 6)*pstar**6)/(1-a-h)


def lee_upper(pstar, reject_upper):
    # For Lee at the listed cutoffs, SSF flips at most one site. There are no
    # weight-seven logicals in this seed. See Appendix E.
    return (432*pstar**5 + 72*pstar**6 + comb(225, 7)*pstar**7)/(1-reject_upper)


def log_odds(p, upper):
    # Bound ln((1-p)/p) from the outside. Decimal.ln is correctly rounded
    # to nearest, so one more adjacent number encloses its rounding error.
    with localcontext() as ctx:
        ctx.prec = 35
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        odds = Decimal(p.denominator-p.numerator)/Decimal(p.numerator)
        y = odds.ln()
        return Q(y.next_plus() if upper else y.next_minus())


def verify_cutoff(cutoff, schedule, rc, rm):
    # A degree-d wire has d+1 suffix columns, with one gate toggle at
    # an endpoint and two in an interior gap. A wait has X rate 2 rc/3.
    # The gate toggle u is at least 4 rc/15. All rates are below 1/2.
    gaps = Counter()
    for row in schedule:
        times = [-1] + sorted(row) + [12]
        for i, j in zip(times, times[1:]):
            gaps[j-i-1, 1 if i == -1 or j == 12 else 2] += 1
    assert sum(gaps.values()) == 981
    total = 108*log_odds(rm, True)
    for (w, g), count in gaps.items():
        prior_lo = (1-(1-4*rc/3)**w*(1-8*rc/15)**g)/2
        total += count*log_odds(prior_lo, True)
    # u <= .267 rc follows by squaring 1 - .534 rc <= sqrt(1-16 rc/15).
    assert 0 < rc <= Q("2e-7") and (1-Q(".534")*rc)**2 <= 1-16*rc/15
    assert Q(10, 3)+7*Q(".267") < Q("5.21")
    a = log_odds(rm+Q("5.21")*rc, False)
    b = log_odds(Q("7.6")*rc, False)
    t = Q(cutoff, 10**6)*total
    aa, tt = {Q("1e-3"): ("6.90", "9.79"), Q("1e-4"): ("9.20", "15.43"),
              Q("1e-5"): ("11.41", "15.53")}[rm]
    assert a > Q(aa) and b > Q("13.39") and t < Q(tt)
    x, y = Q(aa)**2, Q("13.39")**2
    assert Q(tt)**2 < min(3*x, x+y, 2*y)
    return t


def check_records(checks, decoders, schedule=None):
    # Reconstruct every distinct syndrome consistent with up to two check
    # columns or one data mechanism. Include zero even for the empty support.
    bits = [1 << j for j in range(108)]
    words = {0, *bits, *(x | y for x, y in combinations(bits, 2))}
    if schedule is None:
        words.update(checks)
    else:
        for support, row in zip(checks, schedule):
            suffix = support
            words.add(suffix)
            for time in sorted(row):
                suffix ^= 1 << row[time]
                words.add(suffix)
            assert suffix == 0
    assert len(words) == (6112 if schedule is None else 6193)
    # The independent decoder computes tags modulo the stabilizer space.
    # Check both stopping records and the two correction classes on every word.
    for word in words:
        stops = set()
        for tags, decode in decoders:
            end, tag = decode(word)
            stops.add(end)
            if word == end:
                assert tag == 0
            else:
                assert end.bit_count() <= 1 and tag == tags[checks.index(word ^ end)]
        assert len(stops) == 1


def check_bernoulli(n, ref, point, flag):
    p, q = Q("1e-6"), Q("1e-4")
    m = ref["geometry"]["checks"]
    def mass(a, b=0):
        return p**a * (1-p)**(n-a) * q**b * (1-q)**(m-b)

    census = ref["interval"]["positive_census"]
    assert census["2,0"] == 0 and HIST[n][0] == {9: census["3,0"]}
    a = Q(flag["aborted"][1])
    if n == 900:
        # At zero or one data errors the check condition needs at least
        # seven or three flipped readouts respectively.
        h = comb(m, 7)*q**7 + n*p*comb(m, 3)*q**3 + comb(n, 2)*p**2
        assert h < Q(".417e-6")
    else:
        h = Q(point["density"]["discard_per_million"][1])/10**6
        assert h < Q(".0134e-6")
    lo = sum(HIST[n][2].values()) * mass(4)
    hi = combined(n, p, a, h)
    baseline = census["3,0"] * mass(3)
    gain = baseline/hi
    assert lo < hi and gain > (45000 if n == 225 else 34000)
    assert hi < (Q("7.85e-22") if n == 225 else Q("4.02e-21"))
    print(n, "Bernoulli: discards/million <=", out((a+h)*10**6),
          "joint rule risk in", out(lo, False), out(hi), "flag ratio >=", out(gain, False))
    if n == 225:
        assert point["cluster_cutoff_millionths"] == 3368
        # Bernoulli weight ratio and cutoff test without floating point.
        assert 9999**3 < 999999**2 and 999999**5 < 9999**8
        assert (Q(".003368")*468)**2 < 3
        reject = Q(point["cluster"]["discard_per_million"][1])/10**6
        assert reject < Q(flag["aborted"][0])
        upper = lee_upper(p, reject)
        assert 0 < 432*mass(5) < upper < lo
    return combined_row(lo, hi, gain, a+h)


def interval(lo, hi):
    return [out(lo, False), out(hi)]


def combined_row(lo, hi, gain, discard):
    return {"risk": interval(lo, hi), "gain_over_flag_lower": out(gain, False),
            "discards_per_million_upper": out(discard * 10**6)}


# One hex digit per VV site. Bit 0 is the complete column, bits 1..3
# omit its first, second or third check in increasing check order.
VV_LOW = "111111999133" * 12
CC_LOW = ("111111999133" * 3 + "333555999133" * 6 +
          "000000888133" * 2 + "222444888133")
MASKS = ("f" * 144, "e" * 144, "e" * 144, "cccaaaeeedff" * 12,
         "dddbbbfffdff" * 3 + "fffffffffdff" * 6 + "cccaaaeeedff" * 2 + "eeeeeeeeedff",
         VV_LOW, CC_LOW, VV_LOW, CC_LOW)
BITS = [1 << j for j in range(108)]


def lee_choices(checks, digits, score=None, cut=None):
    choices = []
    assert len(digits) == 144
    for x, digit in zip(checks[:144], digits, strict=True):
        offsets = [0] + [b for b in BITS if b & x]
        if score is not None:
            actual = sum(1 << j for j, d in enumerate(offsets)
                         if ceil(10**6 * score(x ^ d)) <= cut)
            assert actual == int(digit, 16)
        choices.append({d for j, d in enumerate(offsets) if int(digit, 16) >> j & 1})
    return choices


def short_tests(checks, decode):
    # Use the bit-plane decoder's *first* action. Its final tag alone
    # would not distinguish a one-move correction from a longer history.
    from inspect import getclosurevars
    local = getclosurevars(decode.__wrapped__).nonlocals
    moves, footprint = local["best_moves"], local["footprints"]
    def first(s):
        hits = moves(s)
        return footprint[(hits & -hits).bit_length()-1] if hits else 0

    def rejects(s):
        phi = first(s)
        return phi.bit_count() > 4 or bool(phi and moves(s ^ phi))

    words = set()
    for x in checks:
        y = x
        while y:
            words.add(y)
            y = (y-1) & x
    assert len(words) == 1575 and not any(map(rejects, words))
    assert not rejects(0) and not any(rejects(a ^ b) for a, b in combinations(BITS, 2))
    # Every five-data lower-bound witness, including one exterior bit.
    for i, x in enumerate(checks[:144]):
        start = 9 * (i//12)
        inside = BITS[start:start+9]
        for d in [0] + inside:
            for e in [0] + BITS[:start] + BITS[start+9:]:
                assert first(x ^ d ^ e) == x and not moves(d ^ e)
    n3 = sum(rejects(a ^ b ^ c) for a, b, c in combinations(BITS, 3))
    assert n3 == 8640
    # Pair all distinct nonzero wire increments once. Two from the
    # same wire XOR to a subset of one column and cannot be rejected.
    keys = sorted(words)
    partners = {x: [y for y in keys[:i] if rejects(x ^ y)] for i, x in enumerate(keys)}
    mixed = {x: sum(rejects(x ^ b) for b in BITS) for x in keys}
    assert max(mixed.values()) == 16 and not any(mixed[x] for x in checks)
    return partners, mixed, n3


def short_discard(laws, norm, h, checks, tests):
    partners, mixed, n3 = tests
    freq = Counter()
    for phi, (even, odd) in zip(checks, laws, strict=True):
        freq.update(even)
        freq.update({d ^ phi: w for d, w in odd.items()})
    assert sum(freq.values()) == 225 * norm
    del freq[0]
    assert freq.keys() <= partners.keys()
    b = Q(sum(freq.values()), norm)
    pairs = Q(sum(freq[x]*sum(freq[y] for y in partners[x]) for x in freq), norm**2)
    pairs += h * Q(sum(mixed[x]*w for x, w in freq.items()), norm)
    counted = pairs + n3*h**3
    lo = (1-b)*(1-h)**108*counted
    hi = counted + b**3/6 + b*b*54*h + b*comb(108, 2)*h**2 + comb(108, 4)*h**4
    return lo, hi


def five_risks(laws, norm, h, pstar, supports, keep, discards):
    # All numerators share the same five-wire or full-wire denominator.
    zero = [even[0] for even, odd in laws]
    background = Q(sum(sum(z.values())-z[0] for z, _ in laws), norm)
    prod0 = prod(zero)
    weights = [h.numerator**k*(h.denominator-h.numerator)**(9-k) for k in range(10)]
    local, peaks = [0, 0], [0, 0]
    for sites, missing in supports:
        start = 9 * (missing//12)
        law = {0: 1}
        for i in sites:
            tmp = Counter()
            for d, c in law.items():
                for z, w in laws[i][1].items():
                    tmp[z ^ d] += c*w
            law = tmp
        assert all((mask | (511 << start)) == (511 << start) for mask in law)
        offset = [0] + BITS[start:start+9]
        prob = {d: sum(w*weights[(z ^ d).bit_count()] for z, w in law.items()) for d in offset}
        mass = prod0 // prod(zero[i] for i in sites)
        largest = sorted(law.values(), reverse=True)
        for j, allowed in enumerate((offset, keep[missing])):
            local[j] += mass * sum(prob[d] for d in allowed)
            peaks[j] += sum(largest[:len(allowed)])
    z = (1-h)**99
    tail = 72*pstar**6 + 72*219*pstar**7 + comb(225, 8)*pstar**8
    den = norm**225*h.denominator**9
    result = []
    for j, (amin, amax) in enumerate(discards):
        # Enclose the exact F once on a 256-bit dyadic grid.
        k, r = divmod(local[j] << 256, den)
        lower, upper = Q(k, 1 << 256), Q(k + bool(r), 1 << 256)
        lower *= (z if j else z + 99*h*(1-h)**98)
        upper = (z if j else 1) * (upper + background*Q(peaks[j], norm**5)) + tail
        result.append((lower/(1-amin), upper/(1-amax)))
    return result


def short_comparison(comp, circ, rows, checks, decode, six, rescore):
    if rescore:
        import sys
        sys.path.insert(0, str(comp / "postselection_v2"))
        from cluster_score import detector_priors, scorer
    supports = [(tuple(x for x in word if x != missing), missing)
                for word in six for missing in word]
    assert len({s for s, _ in supports}) == 432
    # Distinct first CC indices have one common row. Identical ones
    # give two distinct lit checks in each of the four common rows.
    rows_cc = [{i//9 for i, b in enumerate(BITS) if b & x} for x in checks[144:]]
    assert all(len(a & b) in (1, 4) for a, b in combinations(rows_cc, 2))
    print("Classifying wire pairs and pure check triples with SSF...", flush=True)
    tests = short_tests(checks, decode)
    if rescore:
        print("Recomputing the BP+LSD decisions for each row.")
    print("Table 4 (0 = Bernoulli, 1..8 = circuit rows in order)")
    print("Point, Lee masks kept, short discards/million [lo,hi], "
          "short risk [lo,hi], Lee risk [lo,hi], risk ratio [lo,hi], discard ratio lower")
    result = []
    for idx, (row, digits) in enumerate(zip(rows, MASKS, strict=True)):
        if "p" in row:
            pstar, h = Q(row["p"]), Q(row["q"])
            rate, schedule = pstar, None
            norm = pstar.denominator
            laws = [({0: norm-pstar.numerator}, {0: pstar.numerator})] * len(checks)
        else:
            rate, rm = Q(row["rc"]), Q(row["rm"])
            schedule, _ = circ["schedule"](checks, cc_first=row["order"] == "CC first")
            h = circ["ancilla_rate"](rate, rm)
            laws, norm = circ["joint_fibres"](schedule, rate)
            pstar = Q("7.6")*rate
        assert all(sum(w.values()) <= norm*pstar for z, w in laws)
        score = scorer(detector_priors(checks, h, schedule, rate)) if rescore else None
        keep = lee_choices(checks, digits, score, row["cluster_cutoff_millionths"])
        n = sum(map(len, keep))
        assert n == (576,432,432,384,507,204,219,204,219)[idx]
        lee = tuple(Q(x)/10**6 for x in row["cluster"]["discard_per_million"])
        short = short_discard(laws, norm, h, checks, tests)
        (wl, wu), (ll, lu) = five_risks(laws, norm, h, pstar, supports, keep, (short, lee))
        assert 0 < short[0] <= short[1] < lee[0] <= lee[1] < 1
        assert 0 < ll <= lu < wl <= wu < lee_upper(pstar, lee[1])
        assert Q(row["density"]["discard_per_million"][1]) < 10**6*short[0]
        if idx == 0:
            assert Q("1.0105") < wl/lu < wu/ll < Q("1.0106")
            distance = 324*pstar**3*(1-pstar)**222*h*(1-h)**107
            assert lee[0]/short[1] > 54 and distance/lu > 74_900_000
            print("Matched distance/Lee lower bound:", out(distance/lu, False))
        else:
            assert Q("2.30") < wl/lu < wu/ll < Q("6.61") and lee[0]/short[1] > 15
            if rm == Q("1e-5"):
                assert lee[0]/short[1] > 2000
        point = {k:row[k] for k in ("model", "order", "p", "q", "rc", "rm") if k in row}
        point.update({
            "cutoff_millionths": row["cluster_cutoff_millionths"],
            "lee_masks_kept_of_576": n,
            "W_discards_per_million": interval(short[0]*10**6, short[1]*10**6),
            "L_discards_per_million": row["cluster"]["discard_per_million"],
            "W_risk": interval(wl, wu),
            "L_risk": interval(ll, lu),
            "W_over_L_risk": interval(wl/lu, wu/ll),
            "L_over_W_discards_lower": out(lee[0]/short[1], False),
        })
        if idx == 0:
            point["matched_distance_over_L_risk_lower"] = out(distance/lu, False)
        result.append(point)
        print(idx, n, out(short[0]*10**6, False), out(short[1]*10**6),
              out(wl, False), out(wu), out(ll, False), out(lu),
              out(wl/lu, False), out(wu/ll), out(lee[0]/short[1], False), flush=True)
    return result


def verify(repo, rescore):
    comp = repo / "comparaciones"
    path = repo / "sectores" / "flag_rates"
    rows = load(comp / "postselection_v2" / "comparison.json")
    flags = load(path / "circuit-flag.json")["rows"]
    pilot = load(path / "pilot-results.json")
    assert len(rows) == 9 and len(flags) == 8
    joint = {}
    for n, base in [(225, pilot["flag225_direct"]), (900, pilot["orbit_bounds"]["900_at_reference"])]:
        ref = load(repo / "sectores" / "referencia" / f"resultado_{n}.json")
        joint[n] = check_bernoulli(n, ref, rows[0], base)

    circ = run_path(str(comp / "circuito_HGP_225.py"))
    independent = run_path(str(comp / "auditar_esquinas_HGP_225.py"))
    _, checks, generators = independent["incidence"]()
    _, checks2, tags2, _, _, run2 = circ["pilot"]["build"]()
    assert checks == checks2
    tags, decode, _ = independent["decoder"](checks, generators)
    decoders = [(tags, decode), (tags2, run2)]
    check_records(checks, decoders)
    # Logical supports of weight six have just one nonzero VV row.
    # One CC site would require a unit syndrome in each of four rows.
    row = checks[:12]
    xor_sum = independent["bit_sum"]
    words = [z for k in range(1, 13) for z in combinations(range(12), k)
             if not xor_sum(row[j] for j in z)]
    assert Counter(map(len, words)) == {6: 6, 12: 1}
    assert all(x.bit_count() == 3 for x in row)
    assert all((x ^ y).bit_count() != 1 for x, y in combinations(row, 2))
    assert all(mask.bit_count() == 4 for mask in checks[144:])
    six = [tuple(12*i+j for j in z) for i in range(12) for z in words if len(z) == 6]
    assert len(six) == 72 and all(xor_sum(tags[j] for j in s) for s in six)
    five = {z for s in six for z in combinations(s, 5)}
    assert len(five) == 432
    for z in five:
        end, tag = decode(xor_sum(checks[j] for j in z))
        assert not end and tag != xor_sum(tags[j] for j in z)
    for cc in (False, True):
        schedule, _ = circ["schedule"](checks, cc_first=cc)
        check_records(checks, decoders, schedule)
    assert max(9*Q(2, 3)+3*Q(8, 15), 8*Q(2, 3)+4*Q(8, 15)) == Q("7.6")
    assert 12*(225+108) - sum(x.bit_count() for x in checks) == 3240
    print("Circuit rows: cutoff-weight upper, extra discards/million upper, "
          "combined risk [lo,hi], flag/combined lower")
    union_rows = [joint[225]]
    for point, base in zip(rows[1:], flags, strict=True):
        assert all(base[k] == point[k] for k in ("order", "rc", "rm"))
        rc, rm = Q(base["rc"]), Q(base["rm"])
        schedule, _ = circ["schedule"](checks, cc_first=base["order"] == "CC first")
        t = verify_cutoff(point["cluster_cutoff_millionths"], schedule, rc, rm)
        a = Q(base["discards_per_million"][1])/10**6
        h = Q(point["density"]["discard_per_million"][1])/10**6
        assert h < Q(".00477e-6")
        pstar = Q("7.6")*rc
        lo = 756*(2*rc/3)**4 * (1-rc)**3236 * (1-rm)**108
        hi = combined(225, pstar, a, h)
        gain = Q(base["risk_per_retained_round"][0])/hi
        lee_discard = Q(point["cluster"]["discard_per_million"][1])/10**6
        upper = lee_upper(pstar, lee_discard)
        assert lee_discard < Q(base["discards_per_million"][0])/10**6
        assert upper < lo < hi and gain > 275 and lo/upper > 66
        if base["order"] == "VV first" and rc == Q("2e-7"):
            assert (a+h)*10**6 < Q("47.762") and hi < Q("4.272e-21")
        union_rows.append(combined_row(lo, hi, gain, a+h))
        print(base["order"], base["rc"], base["rm"], out(t), out(h*10**6),
              out(lo, False), out(hi), out(gain, False))

    data = short_comparison(comp, circ, rows, checks, decode, six, rescore)
    for point, both in zip(data, union_rows, strict=True):
        point["combined"] = both
    return {"rows": data, "combined_900_bernoulli": joint[900]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, nargs="?", default=Path(__file__).resolve().parent,
                        help="root directory of the reproduction package")
    parser.add_argument("--output", type=Path, help="write a new JSON file with the risk intervals")
    parser.add_argument("--recount", action="store_true", help="rebuild the data histograms")
    parser.add_argument("--score", action="store_true", help="recompute BP+LSD decisions")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable Python assertions (omit -O).")
    folder = args.release.resolve()
    if args.recount:
        recount(folder)
    results = verify(folder, args.score)
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(results, stream, indent=2)
            stream.write("\n")

