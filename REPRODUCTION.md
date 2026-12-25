# Reproduce the SSF results · version 6

The [paper](manuscrito/Silent_logical_failure_in_small_set_flip_decoding.pdf) studies one noisy round of small-set-flip (SSF) decoding. Download [`ssf-qec-reproduction-v6.zip`](https://doi.org/10.5281/zenodo.25640939) from Zenodo or use the [`circuit-postselection-v6` release](https://github.com/vicenzoscavino1999/ssf-qec-reproduction/releases/tag/circuit-postselection-v6) on GitHub. Both provide the same compact package with the manuscript, code and reference results.

## 1. Start here

Extract the ZIP and open a terminal in the directory containing `reproducir.py`. Use 64-bit Python 3.12 with assertions enabled. On Windows, `py -3.12` can replace `python`. These commands run offline with the standard library.

~~~sh
python reproducir.py quick
python reproducir.py postselection
~~~

**`quick`** verifies the SHA-256 manifest, checks the (17,18) certificate and both panels of Table 4, and reconstructs the intervals in Table 2 from stored sector counts. At independent data and readout rates `p = 1e-6` and `q = 1e-4`, expect the following outward-rounded bounds.

| Qubits | Lower bound | Upper bound |
| --- | ---: | ---: |
| 225 | 3.24009 × 10⁻¹⁴ | 3.27319 × 10⁻¹⁴ |
| 900 | 8.63039 × 10⁻¹⁴ | 9.69644 × 10⁻¹⁴ |

**`postselection`** recomputes the combined, short-run and Lee risk bounds using stored histograms, discards and score decisions. It compares the complete result with [retained_risks.json](comparaciones/postselection_v2/retained_risks.json). The two optional switches in Section 2 replace the histograms and decisions with fresh calculations.

Each command prints `OK` and the location of `resultado.json`. Run directories are created under `resultados_ssf/` beside the source folder. Use `--output DIR` to choose a new directory outside the source tree. The log names in `resultado.json` identify each calculation. Commands from earlier releases, including `rapido`, `tasas`, `sectores` and `postseleccion-v2`, remain available.

## 2. Recompute a result

Run `python reproducir.py ACTION` with the action in the middle column. Each action reads the included inputs independently. Outputs go to the run directory.

| Result | Action | What to look for |
| --- | --- | --- |
| Rate certificates, Table 1 and Appendices B–C | `rates` | The (3,4) Bernoulli and circuit rectangles and the (17,18) bounds. See `01-verify_high_degree.log` and the twelve ratios in `06-verificar_H5A_3_4_esquina_2.log`. |
| Distance-six codes, Table 2 | `sectors` | Fresh counts in `censo/resultado_225.json` and `censo/resultado_900.json`. Two data faults and one wrong readout give 324 and 864 silent inputs. |
| Bernoulli flag and higher rates, Table 3 and Appendix E | `flag` | Rebuilds the census and orbit bounds. See [output fields](sectores/flag_rates/README.txt) for `marca-tasas.json`. |
| Circuit flag, Table 3 | `circuit-flag` | `marca-circuito.json` gives eight rows. For VV first at `(2e-7,1e-5)` the gain over keeping all rounds is at least 257. |
| Experimental observations, Table 3 | `kunlun` | [Kunlun inputs and expected results](#kunlun-records-in-table-3). |
| Nine postselection settings, Table 4 | `postselection` | `retained_risks.json` includes both schedules, the Bernoulli comparison and the combined test on 900 qubits. |
| Row inequalities, density bounds, matched schedules and printed comparison, Tables 4 and 8 | `tables` | The first three logs give the twelve ratios, the Bernoulli density bounds and the four pairs of schedules. `04-comparison_table.log` checks all 18 printed rows. |
| Strip estimates and costs, Tables 5, 9 and 10 | `quick` | `tablas_tiras/` contains the table rows and `resources.json`. The same action checks Figure 1, Figures 5–7, the Bernoulli flag and the negative zero in Appendix B. |
| Affine instance, Table 6 and Appendix D | `f17` | Logical masks, implicit comparisons and [1,214 circuit traces](certificados/sector_f17/README.txt) in `certificate.jsonl`. The sufficient truncation orders are 227,000 and 113,000. |
| 225-qubit pilot, Table 7 | `pilot` | Three deterministic Bernoulli intervals and eight stratified circuit intervals in `piloto/piloto_HGP_225_esquinas_20261124.json`. |
| PATH25, Appendix E | `path25` | Two decoders agree on 4,096 syndromes. The census covers 524,288 assignments and the cutoff is complete at eight noisy locations. |
| Rare-event estimates, Tables 11–12 | `comparisons` | Recomputes estimates and chain diagnostics from stored samples. See Section 4 to regenerate them. |
| Manuscript and seven figures | `pdf` | Builds the article in three pdfLaTeX passes and checks the final log for unresolved citations and cross-references. |

### High-degree rates

Run `python -I -S -B verify_high_degree.py` for just the (17,18) proof. The Bernoulli rectangle extends to `p = 1.25e-29` and `q = 2e-10`. The circuit rectangle extends to `r_c = 3.5e-31` and `r_m = 2e-10`. The final line begins with `PASS`. The affine calculation uses the same endpoints. The earlier inputs in `certificados/f17/` document the preceding bound.

### Postselection on 225 qubits

The first panel of Table 4 compares the SSF flag, the seven-check input test and their union. The second compares keeping only short SSF runs (`W`, no move or one single-qubit move) with the BP+LSD cluster score of Lee et al. (`L`). The JSON gives probabilities per retained round and discards per million attempts. The table scales the flag and input risks by `1e18` and the short-run and Lee risks by `1e30`. The combined upper bound is unscaled.

At `(p,q) = (1e-6,1e-4)` Lee discards over 54 times as many rounds as `W`. The risk ratio `W_over_L_risk` is between 1.0105 and 1.0106. At the eight circuit points the ratio lies between 2.30 and 6.61. The short-run, Lee and combined bounds are deterministic for the specified decisions. The circuit risk for the seven-check test uses the pilot's stratified intervals, with joint coverage above 98.54% under independent trials within each stratum.

To regenerate the score decisions, install the pinned environment with Python 3.12 and Git.

~~~sh
python -m venv ../ssf-env
~~~

Activate it with `..\ssf-env\Scripts\Activate.ps1` in PowerShell or `. ../ssf-env/bin/activate` in a POSIX shell. Then run

~~~sh
python -m pip install -r comparaciones/postselection_v2/requirements.txt
python reproducir.py postselection --score --recount
~~~

- `--score` repeats 576 decisions per point with the [pinned Lee scorer](https://github.com/seokhyung-lee/ldpc-post-selection/tree/4e5989a6c0aed8f140840979652645423e2f21f1).
- `--recount` rebuilds the three- and four-data histograms with C++17 on the 225- and 900-qubit codes. Either switch can be used alone.
- `python reproducir.py calibrate` separately rebuilds the nine cutoffs and discard intervals in `comparison.json` with four workers. It uses the input distribution to set each cutoff. The file also contains the initial risk bounds.
- `python reproducir.py meister-225` separately recomputes the [matched-discard comparison](comparaciones/postselection_v2/meister_225/README.md) at the Bernoulli point. Use `matched_distance_over_L_risk_lower` in the first row of `retained_risks.json` for the factor above 74,900,000 after the five-data refinement.

### Software for optional runs

The reference platform is Windows x64 with Python 3.12.10. The C++17 actions `sectors`, `flag`, `dss-225`, `splitting-225` and the `--recount` option use Visual Studio x64 Build Tools on Windows with AVX2 and BMI2. The first three actions and `--recount` also support GNU C++ on x86-64. Use Windows for PATH25, the 61-qubit chain checks, the splitting runs and strip production. For `pdf` install pdfLaTeX, TikZ, PGFPlots and the packages listed in the [preamble](manuscrito/Silent_logical_failure_in_small_set_flip_decoding.tex).

### Kunlun records in Table 3

Use a Python 3.12 environment. The BP+LSD environment above already includes these dependencies.

~~~sh
python -m pip install -r kunlun/requirements.txt
python reproducir.py kunlun
~~~

The command downloads about 24 MB from the [pinned source](https://github.com/ZhideLu/Exp_BivariateBicycleCode/tree/09cc674091116ee898f8c8bbb2c9c57817e36f1c/18_4_4) and verifies three SHA-256 hashes before loading any inputs. For an offline run, extract [Wang et al., v1.1.3](https://doi.org/10.5281/zenodo.17706106) and point to its `18_4_4` directory.

~~~sh
python reproducir.py kunlun --kunlun-dir "/path/to/18_4_4"
~~~

Both paths compare `kunlun.json` with the archived [reference output](kunlun/results.json). In 63,758 leakage-filtered one-cycle shots, the flag discards 9,895 shots including 164 observed failures. The observed rate falls from 225/63,758 (0.353%) to 61/53,863 (0.113%). The ratio is 3.12 with a nominal paired 95% bootstrap interval of 2.56–3.94. These are observations on the [[18,4,4]] code with noisy terminal readout. [Scoring rule and uncertainty](kunlun/README.md)

## 3. Evaluate another pair of Bernoulli rates

```sh
python reproducir.py regional --qubits 900 --p 4e-7 --q 5e-5
```

Choose `--qubits 225` or `900`. For positive rates, Corollary 6 requires `q <= 1e-4` and `z_p/z_q <= 9999/999999`, where `z_x = x/(1-x)`. You can enter a decimal, fraction or scientific notation. When `p = 0` and `0 <= q <= 1e-4`, the probability is zero.

For the example above, the interval is approximately `[6.7622e-15, 7.9308e-15]` (rounded outward). In `resultado.json`, `regional.lower` is the two-data, one-readout mass rounded down. The upper endpoint allows a remainder of up to 1.80% of that mass on 225 qubits or 17.28% on 900. `regional.estimate` gives the harmonic estimate and `regional.max_relative_percent` bounds its relative error (`null` at exact zero). At the rates of Table 2, the table uses additional sectors, so its endpoints can differ from the regional calculation.

## 4. Repeat the sampling and strip runs

`dss-225` repeats one million draws with replacement from the two-data, one-readout stratum, then enumerates all 2,721,600 inputs in that stratum. In `dss225.json` the reference sample has 119 silent failures and the census has 324. The sampling commands use the recorded seeds. To regenerate the splitting chains, run `splitting-225` or `splitting-61`. The recorded runs took 161.91 s on 225 qubits (28 rate levels) and 2.49 h on 61 qubits.

For strip production on Windows x64, extract `REPRODUCCION_SSF_QEC_20261125.zip` from [Zenodo release 6](https://doi.org/10.5281/zenodo.25640939) into a separate directory (15 GB for download and extraction together). Run the strip commands in that directory using the names in its original launcher. Its 1,412 catalog fragments and strip programs are the ones used for this revision. The runs allow 24 GiB of aggregate memory. A 32 GiB machine is recommended. To verify the recorded runs, use `python tiras/reproduce.py verify-recorded`. This command includes the catalog checks. To recompute the intervals, run the two commands below in order. The second reads the output directory of the first.

```powershell
python reproducir.py tiras-1 --salida ../ssf-results/strip-1
python reproducir.py tiras-2 --previa ../ssf-results/strip-1 --salida ../ssf-results/strip-2
```

The first run took 3.32 h on the reference machine, with a 6.5 h budget. The second adds the 523-qubit strip and has a 9 h budget. Each run allows up to 60 GB of output. To regenerate the catalogs themselves, use `python reproducir.py catalogos` (8 h budget, 24 GiB aggregate RAM, 60 GB output). [Strip files](tiras/README.txt)
