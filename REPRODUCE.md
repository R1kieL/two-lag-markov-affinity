# Reproducing the calculations

[Overview](README.md) · [Review priorities](REVIEW.md) · [All papers](GUIDE.md)

## Version 0.1

The [GitHub Actions workflow](https://github.com/R1kieL/two-lag-markov-affinity/actions/workflows/reproduce.yml?query=branch%3Amain) builds all 21 papers and the reference volume from clean inputs. Its downloadable artifact contains regenerated files, checksums, test logs and the build environment. The [workflow source](.github/workflows/reproduce.yml) records the exact commands. The [file manifest](SHA256SUMS) covers the distributed inputs and outputs. Run `sha256sum -c SHA256SUMS` at the top of the extracted full archive to check the files.

## Study after the freeze

The [independent study](followup/rigidity/README.md) has its own pinned dependencies and clean build. From the repository root, in a fresh Python 3.12 environment, run

~~~text
python -m pip install -r followup/rigidity/requirements.txt
python -B followup/rigidity/reproduce.py
python -B followup/rigidity/reproduce.py --full --identical
~~~

The third command adds Tectonic compilation and a byte comparison. The [earlier follow-up](followup/README.md) has a separate check. Neither is included in the counts below.

## Frozen collection

Use Python 3.12 in a new virtual environment. From the repository root, with that environment active, run

~~~text
python -m pip install -r requirements.txt
python -m pip check
python -B reproduce.py
~~~

The short route checks the gap bound, the two fixed pairs, seven polygon constructions and the moment estimate. It needs no TeX installation. The data are synthetic. The supplied integer witnesses eliminate the need for an optimization solver.

For a complete build install Tectonic separately and run

~~~text
python -B reproduce.py --full
~~~

The [driver](reproduce.py) copies only Python, TeX, dependency specifications and the three JSON witnesses into an empty workspace. It runs 45 commands in separate Python processes, including figure generators. It builds 19 manuscripts and a collection, then compares all 20 PDFs and ten figures with the supplied files. It never replaces the originals. Use the following options as needed.

| Option | Effect |
|---|---|
| `--tectonic PATH` | Select an executable outside the search path. The first run may fetch TeX packages. |
| `--keep tmp/rebuilt` | Keep intermediate logs and regenerated files in a **new** directory. |
| `--identical` | With `--full`, fail on a missing or byte-different reference file. |

The reference run used Windows, Python 3.12.5, the versions in [requirements.txt](requirements.txt) and Tectonic 0.17.0+20260731. The driver sets one BLAS thread, deterministic TeX timestamps per edition and a private Matplotlib cache. It unsets the time override for figures. Fonts, platform libraries and TeX packages can affect binary output. If the bytes differ, inspect the retained logs, numerical checks, figure labels and typesetting before replacing any reference file. Keep assertions enabled. [Build inputs and checkpoints](REVIEW.md#what-the-checks-can-establish) describe the evidence.

On the reference system all 30 regenerated files matched byte for byte. The standalone checks cover 561 pages and 1,586 internal destinations. They compare 84 external link annotations with 42 distinct URLs in the TeX sources. These are offline comparisons. The 411-page volume has 425 bookmarks and 1,584 links, including return links to the contents.

## Targeted checks

~~~text
python -B verify_sharp_gap.py
python -B verify_finite_gap.py
python -B verify_caps.py
python -B verify_audit.py
python -B verify_handful.py
python -B verify_sparse_clock.py
~~~

The [sharp-bound checks](verify_sharp_gap.py) verify the scalar lemma with rational arithmetic and enclose the example by interval arithmetic. They also test nonnormal matrices, paired resolvents, the small-gap expansion and explicit Markov realizations. [Figure source](sharp_figure.py) · [Sampling plot](figures/sharp_gap.pdf)

The [fixed-data checker](verify_finite_gap.py) uses mpmath, the standard library and the local cycle-cap module. It verifies the two [integer witnesses](certificates) by exact elimination, then checks transcendental data by interval arithmetic. It also rebuilds the five-state counterexample from its rates. Direct matrix and asymptotic checks are numerical diagnostics. [Figure source](dimension_figure.py) · [Dimension plot](figures/dimension.pdf)

The [cycle-cap checker](verify_caps.py) uses exact polynomial reduction for zero identities, interval arithmetic for strict signs and floating-point finite chains for convergence diagnostics. The [adversarial checks](verify_audit.py) reconstruct the two dual slacks by matrix multiplication, use characteristic polynomials to verify positive definiteness, inject invalid inputs and enumerate small graphs. A changed sign should fail even when the rest of the witness is intact.

The [collection builder](build_collection.py) adds the [reader](paper/reader.tex) to twelve standalone papers. It normalizes grayscale operators, rebuilds the navigation and checks the contents, bookmarks and link destinations. Its input PDFs must already exist. To rebuild only the volume use `python -B build_collection.py` with Tectonic on the path.

### Optional search for fresh certificates

In a separate Python 3.12 environment, use the following commands with a new destination directory.

~~~text
python -m pip install cvxpy==1.9.4 clarabel==0.11.1 numpy==2.5.5 scipy==1.18.1 mpmath==1.4.1
python -B search_certificates.py --out tmp/independent
python -B verify_finite_gap.py --certificates tmp/independent
~~~

The [solver](search_certificates.py) proposes rational witnesses. Floating-point results may vary across machines. Accept a proposed witness only after the independent checker passes. The supplied witnesses can be checked without any semidefinite solver.

### Small-gap and classification checks

The [numerical checks](verify_prefactor.py) cover the leaf construction, clock adjustment, weighted rings and short-cycle embeddings. The [mode calculation](mode_bounds.py) encloses the full limiting response of selected smooth rings by interval polynomial integration. Each selected ring's cost is enclosed to within $4\times10^{-8}$, while the all-network optimum has a wider interval. The [first figure](figures/prefactor.pdf) uses the simpler one-mode constructions and periodic quadrature from [the envelope calculation](envelope.py). The [network checks](network_checks.py) solve the linear programs, compare generalized eigenvalues with the alternating-link formula, test the phase and rotation arguments, and generate the [second figure](figures/networks.pdf).

The classification and fixed-lag tests are `python -B verify.py`, `python -B verify.py --region` and `python -B check_region.py`. The last command regenerates the diagram. Several individual scripts update their own figures when run in place.

## Inspect the full sequence

The lists `FULL` and `EDITIONS` at the top of [reproduce.py](reproduce.py) record the order of operations and compilation epochs. All of these checks can be run separately. The [results reference](RESULTS.md) gives the example calculator invocations. Keep optional search runs in a separate environment.
