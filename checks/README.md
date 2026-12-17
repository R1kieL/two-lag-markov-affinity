# Reproducing the calculations

[Overview](../README.md) · [Review priorities](../guide/REVIEW.md) · [All papers](../guide/README.md)

## Check the two main papers

Download the [two-paper archive](https://github.com/R1kieL/two-lag-markov-affinity/releases/download/v0.2/two-lags-core-v0.2.zip) or use the complete repository. From the extracted folder or repository root, in a fresh Python 3.12 virtual environment, run

~~~text
python -m pip install -r requirements.txt
python -m pip check
python -B reproduce.py --core
~~~

This runs three scripts on synthetic inputs. The [sharp-bound check](verify_sharp_gap.py) tests the scalar inequalities and the five-site ring. The [rigidity check](../followup/rigidity/check_rigidity.py) tests the network argument and the change of clock. The [product check](../followup/rigidity/product_cycles.py) tests the comparison with a decomposition of the current. These checks need neither TeX nor an optimization solver. See the [review notes](../guide/REVIEW.md#what-the-checks-can-establish) for the limits of this evidence.

To build the two papers, the figure and their [reading copy](../output/pdf/readers/two-lags.pdf) from source, install Tectonic and add `--full`. This requires no other manuscripts.

~~~text
python -B reproduce.py --core --full --keep tmp/core-build
~~~

To make a portable two-paper archive from a complete checkout, run `python -B checks/core_package.py tmp/two-lags.zip`. The [packager](core_package.py) includes the two original PDFs, the reading copy, sources, checks, citation records, license and a checksum manifest. The extracted package selects the core checks by default. You can also run [the equality paper alone](../followup/rigidity/README.md#reproduction).

## Rebuild or check the complete repository

| Command | Coverage |
|---|---|
| `python -B reproduce.py` | Four short tests for the gap, fixed pairs, cycle caps and moment bound. |
| `python -B checks/check_guide.py` | Offline checks of the reading paths, references, theorem locations and links. |
| `python -B reproduce.py --full --keep tmp/rebuilt` | 45 checks and figure generators in this directory plus three checks for the follow-ups. Rebuild all 21 papers, the historical collection, ten figures and both reading copies. |

The [driver](../reproduce.py) stages source files, dependency lists and any required JSON witnesses in clean directories. No reference PDFs or figures enter the build. Original files are used for comparison. The [reader builder](readers.py) checks the copied page contents, labels, bookmarks and destinations including those outside the seven-page selection.

* `--keep PATH` preserves intermediate files and logs in a **new** directory. Otherwise the driver uses a temporary directory.
* `--tectonic PATH` selects an executable. Tectonic may fetch packages on first use.
* `--identical` with `--full` fails if any expected file is missing or differs by a byte. The core comparison covers four files and the full comparison covers 34. Keep assertions enabled.

The reference system uses Windows, Python 3.12.5, the dependencies in [requirements.txt](../requirements.txt) and Tectonic 0.17.0+20260731. Fonts, platform libraries and TeX packages can affect binary output. The [workflow](../.github/workflows/reproduce.yml) runs the complete build and [compares outputs](../.github/compare_outputs.py) by bytes, with text and rendered-page comparisons for PDFs and pixel comparisons for PNGs if the bytes differ. The two reading copies repeat original pages and are excluded from the count of manuscripts.

Run `sha256sum -c SHA256SUMS` at the root of an unpacked archive to verify its [manifest](../SHA256SUMS). To check historical paths or reproduce the published build exactly, use the [original v0.1 tree](https://github.com/R1kieL/two-lag-markov-affinity/tree/v0.1).

## Citation and reuse

Cite a paper by its title, theorem or section and source version. Use its original page numbers even when reading a selection. The [main bibliography](../CITATION.bib), [earlier follow-up](../followup/CITATION.bib) and [equality paper](../followup/rigidity/CITATION.bib) point to the unchanged v0.1 papers. The [software record](../CITATION.cff) describes the v0.2 verification software. Cite the software version used for the calculation.

The papers are unsigned working drafts developed with OpenAI Codex. They await independent review. Papers, sources, original figures and documentation use CC BY 4.0 with attribution to R1kieL. Code uses MIT. See the [license](../LICENSE) for terms.

## Targeted checks

Run commands below from the repository root. For commands printed in the original nineteen papers with a bare Python filename, run them from this directory. Use the follow-ups’ own instructions for their checks.

~~~text
python -B checks/verify_sharp_gap.py
python -B checks/verify_finite_gap.py
python -B checks/verify_caps.py
python -B checks/verify_audit.py
python -B checks/verify_handful.py
python -B checks/verify_sparse_clock.py
~~~

The [sharp-bound checks](verify_sharp_gap.py) verify the scalar lemma with rational arithmetic and enclose the example by interval arithmetic. They also test nonnormal matrices, paired resolvents, the small-gap expansion and explicit Markov realizations. [Figure source](sharp_figure.py) · [Sampling plot](../figures/sharp_gap.pdf)

The [fixed-data checker](verify_finite_gap.py) uses mpmath, the standard library and the local cycle-cap module. It verifies the two [integer witnesses](certificates) by exact elimination, then checks transcendental data by interval arithmetic. It also rebuilds the five-state counterexample from its rates. Direct matrix and asymptotic checks are numerical diagnostics. [Figure source](dimension_figure.py) · [Dimension plot](../figures/dimension.pdf)

The [cycle-cap checker](verify_caps.py) uses exact polynomial reduction for zero identities, interval arithmetic for strict signs and floating-point finite chains for convergence diagnostics. The [adversarial checks](verify_audit.py) reconstruct the two dual slacks by matrix multiplication, use characteristic polynomials to verify positive definiteness, inject invalid inputs and enumerate small graphs. A changed sign should fail even when the rest of the witness is intact.

The [collection builder](build_collection.py) adds the [reader](../paper/reader.tex) to twelve standalone papers. It normalizes grayscale operators, rebuilds the navigation and checks the contents, bookmarks and link destinations. Its input PDFs must already exist. To rebuild only the volume use `python -B checks/build_collection.py` with Tectonic on the path.

### Optional search for fresh certificates

In a separate Python 3.12 environment, use the following commands with a new destination directory.

~~~text
python -m pip install cvxpy==1.9.4 clarabel==0.11.1 numpy==2.5.5 scipy==1.18.1 mpmath==1.4.1
python -B checks/search_certificates.py --out tmp/independent
python -B checks/verify_finite_gap.py --certificates tmp/independent
~~~

The [solver](search_certificates.py) proposes rational witnesses. Floating-point results may vary across machines. Accept a proposed witness only after the independent checker passes. The supplied witnesses can be checked without any semidefinite solver.

### Small-gap and classification checks

The [numerical checks](verify_prefactor.py) cover the leaf construction, clock adjustment, weighted rings and short-cycle embeddings. The [mode calculation](mode_bounds.py) encloses the full limiting response of selected smooth rings by interval polynomial integration. Each selected ring's cost is enclosed to within $4\times10^{-8}$, while the all-network optimum has a wider interval. The [first figure](../figures/prefactor.pdf) uses the simpler one-mode constructions and periodic quadrature from [the envelope calculation](envelope.py). The [network checks](network_checks.py) solve the linear programs, compare generalized eigenvalues with the alternating-link formula, test the phase and rotation arguments, and generate the [second figure](../figures/networks.pdf).

The classification and fixed-lag tests are `python -B checks/verify.py`, `python -B checks/verify.py --region` and `python -B checks/check_region.py`. The last command regenerates the diagram. Several individual scripts update their own figures when run in place.

## Inspect the full sequence

The lists `FULL` and `EDITIONS` at the top of [reproduce.py](../reproduce.py) record the order of operations and compilation epochs. All of these checks can be run separately. The [subject guides](../guide/README.md) give the example calculator invocations. Keep optional search runs in a separate environment.
