# Postselection on the Kunlun [[18,4,4]] code

## Fixed protocol

Use only the authors' leakage-filtered Z-memory shots for one cycle of the [[18,4,4]] code in Kunlun release v1.1.3. Pool the two preparation groups in their observed proportions and report each group separately. Use qubit order L0 through L8, R0 through R8. The seven measured Z checks are 0, 1, 2, 5, 6, 7, 8, in that order.

For a shot with prepared data string x and measured check bits m, give the decoder only s0 = m XOR Hz x. Its data-flip candidates are all distinct nonempty subsets F of the supports of the seven supplied X generators, with nonempty footprint u = Hz F and 2 |u| >= 3 |F|. The coefficient 3 carries over the numerical cutoff of the (3,4) benchmark. Kunlun has nonuniform measured column weights and is a different code. Score = (|s|-|s XOR u|)/|u|. Take the maximum when it is at least 1/100; ties prefer the larger F and then the smaller integer mask (L0 is bit 0). Record a flag if at least one move was made and the final decoder syndrome is nonzero. The rule is fixed before scoring any logical outcomes.

For final measured data y and correction C, compute r = y XOR x XOR C. Count an observed silent block failure only if Hz r = 0 and Lz r has at least one nonzero component among the four logical parities. Compare failure probability per input shot with failure probability per retained shot under the same corrections. Report flagged and retained denominators and observed failures, risk difference and ratio. The discard fraction is relative to the already leakage-filtered input. This endpoint includes terminal readout noise.

For sampling uncertainty use the paired two-by-two table (flag, observed failure) within each of the two preparations. Resample its four cells jointly at fixed group sizes with 100,000 multinomial bootstrap replicates, seed 20261205. Percentile intervals are nominal 95%, conditional on the recorded preparations and independent sampling within each. They do not cover calibration changes or unmeasured hardware drift.

## Inputs and output

Follow the [reproduction guide](../REPRODUCTION.md#kunlun-records-in-table-3) from the package root. The data come from Wang et al., [Nature Physics 22, 308–314 (2026)](https://doi.org/10.1038/s41567-025-03157-4). The three inputs are part of [release v1.1.3](https://doi.org/10.5281/zenodo.17706106) in [the 18_4_4 directory](https://github.com/ZhideLu/Exp_BivariateBicycleCode/tree/09cc674091116ee898f8c8bbb2c9c57817e36f1c/18_4_4).

| Relative path | Purpose |
| --- | --- |
| `Set_decoder_para_18_4_4.pkl` | Check and logical matrices |
| `Experimental_data/remove_leakage_ldpc_test_result_logical_Z_cycle_num=1` | Single-cycle records |
| `Experimental_results/Logical_Z_num_cycles_1.mat` | Reference detector outcomes |

The script checks the SHA-256 of each input before decoding it and tests the complete shot record against the reference detector outcomes. The wrapper compares the full output, including all bootstrap endpoints, with [results.json](results.json). The external records remain in the experimental authors' archive.

## Result on the archived shots

| Policy | Retained input shots | Observed silent block failures | Risk per retained shot |
| --- | ---: | ---: | ---: |
| Keep all | 63,758 | 225 | 0.35290% |
| Discard flagged shots | 53,863 | 61 | 0.11325% |

The flag identified 164 of the 225 observed silent failures (72.89%) and discarded 9,895 of 63,758 shots (15.52%). The observed risk ratio, keep-all divided by keep-unflagged, was 3.116 (nominal paired 95% bootstrap interval 2.557 to 3.943). The absolute risk reduction was 0.23965 percentage points (0.20087 to 0.28014). The observed risk ratios in the two preparations were 2.56 and 3.92. All percentages use the leakage-filtered sample.

Both policies apply the same offline correction to each shot. The terminal bits are used only for scoring after the discard decision. The estimator measures a block-level change in at least one of four logical Z parities subject to a zero observed residual Z syndrome. The experiment supplies noisy terminal bits. The 225-qubit HGP certificates concern a different code, noise model, and ideal terminal readout.
