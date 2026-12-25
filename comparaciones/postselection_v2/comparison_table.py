"""Check both panels of Table 4 against their numerical certificates."""
import json
import re
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FLAGS = ROOT / "sectores/flag_rates"


def read(path):
    return json.loads(path.read_bytes())


def encloses(cell, bounds, scale=1):
    left, right = map(Q, cell.strip("[]").split(","))
    low, high = (Q(x) * scale for x in bounds)
    assert left <= low <= high <= right, (cell, bounds, scale)


def check():
    tex = next((ROOT / "manuscrito").glob("*.tex")).read_text(encoding="utf-8")
    table = tex.split(r"\label{tab:input-postselection}")[1].split(r"\end{table}")[0]
    lines = [line.removesuffix(r"\\").strip().split(" & ") for line in table.splitlines()
             if line.startswith(("Bern. &", "VV &", "CC &"))]
    assert len(lines) == 18
    inputs = read(HERE / "comparison.json")
    seven = read(HERE / "meister_225/results.json")["seven_lit_checks"]
    retained = read(HERE / "retained_risks.json")
    flags = [read(FLAGS / "pilot-results.json")["flag225_direct"],
             *read(FLAGS / "circuit-flag.json")["rows"]]
    for i, (point, result, ssf) in enumerate(zip(inputs, retained["rows"], flags, strict=True)):
        upper, lower = lines[i], lines[i + 9]
        label, readout, rate, flag_risk, d_drop, d_risk, union = upper
        _, _, _, w_drop, w_risk, cutoff, l_drop, l_risk, ratio = lower
        assert upper[:3] == lower[:3]
        keys = ("model", "order", "rc", "rm") if i else ("model", "p", "q")
        assert all(point[k] == result[k] for k in keys)
        assert label == (point["order"][:2] if i else "Bern.")
        assert Q(rate) == Q(point["rc" if i else "p"]) * 10**7
        assert Q("1e" + readout.split("{")[1].split("}")[0]) == Q(point["rm" if i else "q"])
        assert int(cutoff) == point["cluster_cutoff_millionths"] == result["cutoff_millionths"]
        assert point["cluster_rejected_21_and_22"] == [324, 32076]
        density = point["density"]
        if i:
            assert all(ssf[k] == point[k] for k in ("order", "rc", "rm"))
            ssf_risk = ssf["risk_per_retained_round"]
            ssf_drop = Q(ssf["discards_per_million"][0])
            density_risk = density["risk_stratified"]
        else:
            assert seven["discard_per_million"] == density["discard_per_million"]
            ssf_risk = [ssf["silent_unflagged"][0], ssf["silent_per_accepted_upper"]]
            ssf_drop = Q(ssf["aborted"][0]) * 10**6
            density_risk = seven["risk_per_retained_round"]
            assert Q(result["matched_distance_over_L_risk_lower"]) > 74900000
        encloses(flag_risk, ssf_risk, 10**18)
        encloses(d_drop, density["discard_per_million"])
        encloses(d_risk, density_risk, 10**18)
        a, b = re.fullmatch(r"\$([\d.]+)\\cdot10\^\{(-\d+)\}\$", union).groups()
        assert Q(result["combined"]["risk"][1]) <= Q(a + "e" + b)
        encloses(w_drop, result["W_discards_per_million"])
        encloses(w_risk, result["W_risk"], 10**30)
        encloses(l_drop, result["L_discards_per_million"])
        assert list(map(Q, result["L_discards_per_million"])) == list(map(Q, point["cluster"]["discard_per_million"]))
        encloses(l_risk, result["L_risk"], 10**30)
        encloses(ratio, result["W_over_L_risk"])
        assert Q(result["L_risk"][1]) < Q(result["W_risk"][0])
        assert Q(result["W_risk"][1]) < Q(result["combined"]["risk"][0])
        assert Q(result["W_discards_per_million"][1]) < Q(result["L_discards_per_million"][0])
        assert Q(result["L_discards_per_million"][1]) < ssf_drop
        print(" & ".join(upper))
        print(" & ".join(lower))
    assert Q(retained["combined_900_bernoulli"]["risk"][1]) < Q("4.02e-21")
    print("Table 4: both panels agree with all nine points.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    check()
