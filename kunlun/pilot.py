"""Reproduce the observed SSF flag outcomes on the one-cycle Kunlun Z-memory records."""
import argparse
import hashlib
import json
import pickle
from io import BytesIO
from urllib.request import urlopen
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.io import loadmat

SOURCE = ("https://raw.githubusercontent.com/ZhideLu/Exp_BivariateBicycleCode/"
          "09cc674091116ee898f8c8bbb2c9c57817e36f1c/18_4_4/")
FILES = {
    "Set_decoder_para_18_4_4.pkl": "864fee7375cea9bb8ecce63e13a3569c97ebf40b393de7f5ae1e0dd41a9f4c11",
    "Experimental_data/remove_leakage_ldpc_test_result_logical_Z_cycle_num=1":
        "5d1566f529a473dfe54b1ced32d7e913b99e622f1c83a49372341272c82a8d7b",
    "Experimental_results/Logical_Z_num_cycles_1.mat":
        "b37b63673f94c52dc844032f683e3f0369997fb49cac024e386ddd07830a09b9",
}
NAMES = [f"q_{side}{i}" for side in "LR" for i in range(9)]
CHECKS = [0, 1, 2, 5, 6, 7, 8]
NBOOT = 100_000
SEED = 20261205


def binary(values):
    values = np.asarray(values)
    if not np.all((values == 0) | (values == 1)):
        raise ValueError("Expected binary records")
    return values.astype(np.uint8, copy=False)


def pack(bits):
    bits = np.asarray(bits)
    assert np.all((bits == 0) | (bits == 1))
    return bits @ (1 << np.arange(bits.shape[-1]))


def unpack(masks, width):
    return ((np.asarray(masks)[..., None] >> np.arange(width)) & 1).astype(np.uint8)


def load_inputs(folder):
    blobs = []
    for name, expected in FILES.items():
        if folder is None:
            with urlopen(SOURCE + name, timeout=90) as response:
                blob = response.read(20_000_000)
        else:
            blob = (folder / name).read_bytes()
        if hashlib.sha256(blob).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for Kunlun input: {name}")
        blobs.append(blob)
    # Deserialize exactly the verified bytes of the three pinned public inputs.
    model, data, reference = blobs
    return pickle.loads(model), pickle.loads(data), loadmat(BytesIO(reference), simplify_cells=True)


def decoder(hx, hz):
    supports = set()
    for row in hx:
        generator = int(pack(row))
        subset = generator
        while subset:
            supports.add(subset)
            subset = (subset - 1) & generator
    actions = []
    for flip in supports:
        footprint = int(pack((hz @ unpack(flip, 18)) % 2))
        if footprint and 2 * footprint.bit_count() >= 3 * flip.bit_count():
            actions.append((flip, footprint))
    actions.sort(key=lambda action: (-action[0].bit_count(), action[0]))

    # Tabulate strictly descending updates; each successor is a smaller-weight state.
    corrections = np.zeros(128, dtype=np.int64)
    stops = np.arange(128)
    steps = np.zeros(128, dtype=int)
    for state in sorted(range(128), key=int.bit_count):
        scores = [Fraction(state.bit_count() - (state ^ foot).bit_count(), foot.bit_count())
                  for _, foot in actions]
        winner = max(range(len(actions)), key=scores.__getitem__)
        if scores[winner] < Fraction(1, 100):
            continue
        flip, foot = actions[winner]
        after = state ^ foot
        assert after.bit_count() < state.bit_count()
        corrections[state] = flip ^ corrections[after]
        stops[state] = stops[after]
        steps[state] = 1 + steps[after]
    flags = (steps > 0) & (stops != 0)
    assert np.array_equal(stops, np.arange(128) ^ pack((unpack(corrections, 18) @ hz.T) % 2))
    return corrections, stops, steps, flags, len(actions)


def evaluate(params, data, reference):
    hx, hz, lz = (np.asarray(params[key], dtype=np.uint8) for key in ("hx", "hz", "lz"))
    assert hx.shape == hz.shape == (7, 18) and lz.shape == (4, 18)
    assert not np.any((hx @ hz.T) % 2) and not np.any((hx @ lz.T) % 2)
    assert data["cycle_num"] == reference["num_cycles"] == 1
    correction, stops, steps, flags, actions = decoder(hx, hz)
    # A zero-syndrome residual is logically trivial precisely in the X stabilizer span.
    stabilizer_words = pack((unpack(np.arange(128), 7) @ hx) % 2)
    assert len(np.unique(stabilizer_words)) == 128
    by_group = []
    seen = set()
    offset = 0
    refs = reference["dict_cycle_z_devents"]
    for i, initial in enumerate(data["random_initial_state"]):
        x = np.array([initial[key] for key in NAMES], dtype=np.uint8)
        m = np.column_stack([data["states"]["cycle_1"][f"q_Z{j}"][i] for j in CHECKS])
        m = binary(m)
        s0 = m ^ ((hz @ x) % 2)
        states = pack(s0)
        seen.update(states.tolist())
        # The correction and discard decision have been determined before reading final data.
        c = unpack(correction[states], 18)
        flagged = flags[states]
        y = np.column_stack([data["final_cycle_states"][key][i] for key in NAMES])
        y = binary(y)
        raw_error = y ^ x
        residual = raw_error ^ c
        physical = (residual @ hz.T) % 2
        logical = (residual @ lz.T) % 2
        silent = ~physical.any(axis=1) & logical.any(axis=1)
        end = offset + len(states)
        assert np.array_equal(s0, refs["cycle_1"][offset:end])
        assert np.array_equal(m ^ ((y @ hz.T) % 2), refs["final"][offset:end])
        # Reconstruct the same endpoint using the published detector records plus the correction.
        expected_physical = binary(refs["final"][offset:end]) ^ unpack(stops[states], 7)
        assert np.array_equal(physical, expected_physical)
        from_span = ~expected_physical.any(axis=1) & ~np.isin(pack(residual), stabilizer_words)
        assert np.array_equal(silent, from_span)
        cell = np.bincount(2 * flagged.astype(int) + silent, minlength=4)
        by_group.append(cell)
        offset = end
    assert offset == len(refs["final"]) == 63758 and len(seen) == 128
    return np.array(by_group), {
        "n_candidates": actions, "observed_distinct_inputs": len(seen),
        "possible_inputs": len(stops), "max_decoder_steps": int(steps.max()),
        "flagged_syndromes": np.where(flags)[0].tolist(),
        "zero_stop_count": int((stops == 0).sum()),
        "nonzero_stop_without_move": int(((stops != 0) & (steps == 0)).sum()),
        "syndrome_records_checked_against_archive": True,
        "logical_endpoint_checked_by_stabilizer_membership": True,
    }


def report(cells):
    kept_ok, kept_bad, flag_ok, flag_bad = map(int, cells)
    total = sum(map(int, cells))
    return dict(shots=total, kept=kept_ok+kept_bad, flagged=flag_ok+flag_bad,
                silent_total=kept_bad+flag_bad, silent_flagged=flag_bad, silent_kept=kept_bad,
                discarded_fraction=(flag_ok+flag_bad)/total, risk_all=(kept_bad+flag_bad)/total,
                risk_kept=kept_bad/(kept_ok+kept_bad))


def intervals(by_group):
    rng = np.random.default_rng(SEED)
    sample = sum(rng.multinomial(int(g.sum()), g/g.sum(), size=NBOOT) for g in by_group)
    kept = sample[:, :2].sum(axis=1)
    n = int(by_group.sum())
    all_risk = (sample[:, 1]+sample[:, 3])/n
    kept_risk = sample[:, 1]/kept
    measures = dict(discarded_fraction=1-kept/n, risk_all=all_risk, risk_kept=kept_risk,
                    risk_difference_all_minus_kept=all_risk-kept_risk)
    if np.all(kept_risk > 0):
        measures["risk_ratio_all_over_kept"] = all_risk/kept_risk
    return {key:np.quantile(values, [0.025, 0.975]).tolist() for key, values in measures.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("code_dir", type=Path, nargs="?",
                        help="Local 18_4_4 directory. Omit to fetch the three pinned inputs.")
    args = parser.parse_args()
    by_group, info = evaluate(*load_inputs(args.code_dir))
    total = report(by_group.sum(axis=0))
    total["risk_difference_all_minus_kept"] = total["risk_all"] - total["risk_kept"]
    total["risk_ratio_all_over_kept"] = total["risk_all"]/total["risk_kept"] if total["risk_kept"] else None
    print(json.dumps(dict(decoder=info, pooled=total, by_preparation=list(map(report, by_group)),
                          nominal_95pct_stratified_paired_bootstrap=intervals(by_group)),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
